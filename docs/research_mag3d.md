# Research notes: 3-D magnetostatics on CAD with air (close-out item B10)

Sources of every published value, formula and solver keyword the 3-D magnetostatic study (`solverstudio/modules/mag3d/`)
and its benchmarks (`tests/bench_mag3d.py`) rely on. Quotes are verbatim (PDF text extracted with pdftotext, or read
from the scanned page); the derivations below the quotes are ours.

## 1. TEAM Workshop Problem 13 (3-D nonlinear magnetostatic model)

URL: https://www.compumag.org/jsite/images/stories/TEAM/problem13.pdf (Compumag TEAM problem statement, scanned)

* "The model is shown in Fig.1. An exciting coil is set between two steel channels, and a steel plate is inserted
  between the channels. The coil is excited by dc current. The ampere turns are 1000 and 3000 AT which is sufficient
  to saturate the steel."
* "The B-H curve of the steel shown in Fig.3 is to be used. The typical values of B(T) and H(A/m) are also shown in
  Fig.3. The curve for high flux densities (B>1.8T) should be approximated by Eq.(1):
  B=μ0H + (aH2 + bH + c) (1.8 B 2.22T) ... B=μ0H + Ms (B 2.22T)"
* "The constants a, b and c are −2.381x10−10, 2.327x10−5, and 1.590 respectively. Ms is the saturation magnetization
  (2.16T) of the steel. Equation (1) shows that the steel part is assumed to be completely saturated when B is higher
  than 2.22T."
* Fig. 3 table (No., B(T), H(A/m)): 1 0 0; 2 0.0025 16; 3 0.0050 30; 4 0.0125 54; 5 0.025 93; 6 0.05 143; 7 0.10 191;
  8 0.20 210; 9 0.30 222; 10 0.40 233; 11 0.50 247; 12 0.60 258; 13 0.70 272; 14 0.80 289; 15 0.90 313; 16 1.00 342;
  17 1.10 377; 18 1.20 433; 19 1.30 509; 20 1.40 648; 21 1.50 933; 22 1.55 1228; 23 1.60 1934; 24 1.65 2913;
  25 1.70 4993; 26 1.75 7189; 27 1.80 9423. (`bh.TEAM13_TABLE`; the same document's last pages carry a second
  "Typewritten data for the B-H curve" with other numbers and a = -2.822e-10, b = 2.529e-5, c = 1.591 - we use the
  Fig. 3 data that the problem text names.)
* Geometry (Fig. 1, "unit : mm"): channels 3.2 thick, 120 + 3.2 long, 126.4 high, 50 wide; centre plate 3.2 thick;
  gap 0.5 between the plate and the channels ("3.2", "0.5", "4.2" in the front view); coil 100 high with 10 above and
  below it to the channel, plan view 25 / 150 / 25 with the corner radii "R25" and "R50". Table 1's coordinates fix
  the positions: centre plate "0.0 x 1.6, −25.0 y 25.0" (half the plate), channel top "15.0 y 65.0 60.0 z 63.2"
  from x = 2.1 to 122.1, channel side "122.1 x 125.3".
* Measured table ("Average flux density |B| in steel plate (1OOOAT, measured)", columns G=0.52(mm) and G=0.47(mm)):
  No. 1-7 (0.0 x 1.6, −25.0 y 25.0, z = 0 ... 60): 1.333/1.354, 1.329/1.339, 1.286/1.304, 1.225/1.245, 1.129/1.138,
  0.985/0.982, 0.655/0.674; No. 8-18 (x = 2.1, 10, 20, 30, 40, 50, 60, 80, 100, 110, 122.1; 15.0 y 65.0,
  60.0 z 63.2): 0.259/0.263, 0.453/0.451, 0.554/0.563, 0.637/0.641, 0.698/0.706, 0.755/0.763, 0.809/0.819,
  0.901/0.907, 0.945/0.958, 0.954/0.968, 0.956/0.968; No. 19-25 (122.1 x 125.3, 15.0 y 65.0, z = 60 ... 0):
  0.960/0.971, 0.965/0.973, 0.970/0.982, 0.974/0.985, 0.981/0.991, 0.984/0.995, 0.985/0.995.
  (`tests/bench_mag3d.py` T13_MEAS; the computed mean |B| = flux through the search coil's section / its area.)

Our B-H curve above 1.8 T: Eq. (1) sampled from H = 9423 A/m (where it gives 1.79997 T) to the parabola's vertex
H = -b / 2a = 48,866 A/m (2.2199 T), then the saturated line B = mu0 H + Ms (`bh.team13_points`). Between the points:
monotone cubic Hermite (Fritsch-Carlson); Elmer gets the same curve as a 440-row table.

## 2. TEAM Workshop Problem 22 (SMES optimization benchmark)

URL: https://www.compumag.org/jsite/images/stories/TEAM/problem22.pdf (Alotto, Baumgartner, Freschi, Jaindl,
Köstinger, Magele, Renhart, Repetto, TU Graz)

* "Two concentric coils carrying current with opposite direction (Fig. 1) and running under superconducting
  conditions offer the opportunity to store a significant amount of energy in their magnetic fields"
* "1. The stored energy in the device should be 180 MJ."
* 2.1 Design Parameters: columns "R1 R2 h1/2 h2/2 d1 d2 ... J1 J2" (mm m m m m, A/mm2), "fixed 2.0 - 0.8 - 0.27 -",
  step row "... 22.5 -22.5".
* 4.1: "R1 + d1/2 < R2 - d2/2" (R the mean radius, d the radial thickness).
* "5.1 3 Parameter Problem, Discrete Case - Best result of the 3 Parameter Problem calculated with (1) and (2) ...":
  "fixed 2.0 - 0.8 - 0.27 -", "results - 3.08 - 0.239 - 0.394 22.5 -22.5", "Energy MJ ... 180.0277", "OF ... 0.08808",
  "B2 stray ... 0.79138".

Benchmark T22: R1 = 2.0 m, h1 = 1.6 m, d1 = 0.27 m, J1 = 22.5 A/mm^2; R2 = 3.08 m, h2 = 0.478 m, d2 = 0.394 m,
J2 = -22.5 A/mm^2; stored energy against 180.0277 MJ. (The stray field B^2_stray, a few microtesla 10 m away from coils
carrying tesla fields, is a cancellation of 1e-6 of the near field: a finite-element field in a truncated air region
cannot resolve it, so it is not scored.)

## 3. Magnetised and magnetisable spheres

URL: https://en.wikipedia.org/wiki/Demagnetizing_field

* the demagnetizing factor "equals 1/3 for a sphere in SI units."
* figure caption, sphere in zero applied field: "the internal B and H are uniform with values B = +2μ0M/3 and
  H = −M/3."
* "the internal magnetic field H is uniform" (a uniformly magnetized sphere in a uniform applied field H0).

Derivation used (`mag3d/exact.py`), including the study's outer sphere R on which B_r = B0 cos(theta) is held
(n x A = n x (B0 x r / 2)): scalar potential psi (H = -grad psi), inside psi = -C r cos(theta) (uniform H = C z),
in the air psi = -(D r + E / r^2) cos(theta). Continuity of psi and of B_r at r = a, and B_r = B0 cos at r = R:

    C a = D a + E / a^2
    mu0 mu_r C + Br = mu0 (D - 2 E / a^3)              (material B = mu0 mu_r H + Br; Br = 0: soft sphere)
    D - 2 E / R^3 = H0 = B0 / mu0

B inside = mu0 mu_r C + Br. R -> infinity: B = 3 mu_r B0 / (mu_r + 2) (soft sphere) and 2 Br / (mu_r + 2) (magnet;
mu_r = 1: 2 Br / 3 = 2 mu0 M / 3, the quote above). Nonlinear sphere: the uniform l = 1 solution still satisfies the
material law point by point, so C solves B(C) = mu0 (D - 2 E / a^3) with E = (C - H0) / (1/a^3 + 2/R^3),
D = C - E / a^3 (bisection on the B-H curve). Energy (S3): integral of mu |H|^2 / 2 inside plus
integral over a < r < R of mu0 |H|^2 / 2 = (2 pi / 3) mu0 integral (g'^2 + 2 g^2 / r^2) r^2 dr, g = D r + E / r^2.

## 4. Force between two magnet spheres

URL: https://en.wikipedia.org/wiki/Force_between_magnets

* "the outside field of such magnets is exactly a dipole field." (uniformly magnetised spheres) and the dipole model
  "is precise even at finite size and distance" for them.
* "the magnetic force for two magnets pointing in the z-direction and aligned on the z-axis": F = -3 mu0 m1 m2 /
  (2 pi z^4) (the page's formula; sign: attraction).

Benchmark F1: two spheres a = 5 mm, Br = 1.2 T along the axis, mu_r = 1, centres d = 15 mm apart:
m = Br (4/3 pi a^3) / mu0 = 0.5 A m^2, F = 3 mu0 m^2 / (2 pi d^4) = 2.963 N. The air sphere (6 x the bounding radius)
changes it by O((d / R)^4) < 1e-3.

## 5. Thick solenoid (coil given by its ampere-turns)

URL: https://en.wikipedia.org/wiki/Biot%E2%80%93Savart_law

* "For a point at a distance x along the center line of the loop, the magnetic field vector at that point is:"
  B = mu0 I R^2 / (2 (x^2 + R^2)^(3/2)) x^ (loop of radius R centred at the origin).

Integrated over a winding of uniform current density J between radii a1, a2 and lengths -b..b (b = L/2), at the
centre: B = mu0 J integral_{a1}^{a2} integral_{-b}^{b} r^2 / (2 (r^2 + z^2)^(3/2)) dz dr
= mu0 J b ln((a2 + sqrt(a2^2 + b^2)) / (a1 + sqrt(a1^2 + b^2))). The outer sphere where B . n = 0 adds, at the centre,
only the image of the coil's dipole moment m = J pi (a2^3 - a1^3) L / 3 (the higher multipoles' images vanish at
r = 0): psi_image = c r cos(theta) with H_r(R) = 0 -> c = 2 m / (4 pi R^3), B_image = -2 mu0 m / (4 pi R^3).
Benchmark C1: a1 = 20, a2 = 30, L = 40 mm, 1000 A-turns: 19.6909 mT free space, 19.6306 mT with R = 187.6 mm.

## 6. Elmer MagnetoDynamics keywords (the second solver)

URL: https://www.nic.funet.fi/pub/sci/physics/elmer/doc/ElmerModelsManual.pdf (Elmer Models Manual, chapter 18
"Computation of Magnetic Fields in 3D")

* "Permeability of Vacuum Real - This constant has the default value 4 π 10-7." (we write 4 pi 1e-7 explicitly; the
  FEniCSx solver uses the same value, `bh.MU0`)
* "Fix Input Current Density Logical - To ensure the divergence-freeness of the source term via performing the
  projection (18.47), the value True should be given for this keyword."
* "Use Piola Transform Logical - ... This keyword must be given the value True when ... second-order approximation is
  used." and "Quadratic Approximation Logical - This keyword can be used to activate the approximation with the edge
  finite elements of second degree"
* "Magnetization i Real - This keyword is used to specify the components of the magnetization Mis" (Body Force).
  The convention B = mu (H + M), i.e. M = Br / (mu0 mu_r) for a magnet B = mu0 mu_r H + Br, was checked on S3
  (B inside agrees with the exact value and with FEniCSx to 1e-5).
* "AV {e} j Real - This keyword is used to the give the vector a in (18.56) in order to prescribe the degrees of
  freedom corresponding to the edge element interpolation of the vector potential."
* "Calculate Elemental Fields Logical - ... Elemental fields are nice in that they can present discontinuities in
  meshes."
* "Linear System Preconditioning String - Here the value None may give better performance than the standard ILU
  preconditioners since the null space of the system matrix may be non-trivial"
* chapter 22 (2-D): "H-B Curve Cubic Real - The H-B curve must be given as a cubic spline." (the 3-D solver reads the
  same Material keyword; we pass a dense (B, H) table - checked on S2 against the exact nonlinear sphere, where both
  solvers agree to 3e-5 T)

Lua expressions instead of MATC for the coil current density: Elmer evaluates the body-force keyword at every node of
every element and its MATC interpreter took over 10 minutes for a 12,000-element coil (2026-12-14); the build prints
"Lua interpreter linked in." and evaluates the same expression (`Real LUA "..."`, tx[0..2] the coordinates) in
seconds.

## 7. The singular curl-curl system: consistent loads and the auxiliary-space preconditioner (B10 follow-up)

URL: https://hypre.readthedocs.io/en/latest/solvers-ams.html (hypre documentation, "AMS")

* AMS "is a parallel unstructured Maxwell solver for edge finite element discretizations of the variational problem"
  (curl alpha curl + beta), "α>0 and β ≥ 0 are scalar, or SPD matrix coefficients."
* beta = 0 (no mass term - magnetostatics): "In either case the resulting problem is only semidefinite", "for
  solvability the right-hand side should be chosen to satisfy compatibility conditions.", "different (in fact simpler)
  version of the AMS solver is offered." (`HYPRE_AMSSetBetaPoissonMatrix(solver, NULL);`), "When iterating with this
  preconditioner, it is advantageous to project on the compatible subspace Ker(G_0^T)."
* The ingredients: "The discrete gradient matrix G representing the edges of the mesh in terms of its vertices.",
  "the matrix representation of the interpolation operator from vector linear to edge finite elements", "The solution
  procedure then is a three-level method using smoothing in the original edge space"; cycles: "`cycle_type=1`:
  multiplicative solver", "`cycle_type=2`: additive solver", "The additive cycles are meant to be used only when AMS
  is called as a preconditioner."

What we do with it (fx_mag3d.py; DOLFINx 0.11 gives G = `fem.discrete_gradient` and Pi = `fem.interpolation_matrix`
without PETSc; hypre itself is not in the Windows pack):
* Compatibility: every load f is projected onto Ker(G^T): f -> f - C KL^-1 G^T f (KL = G^T M G the Lagrange stiffness,
  C = M G the mixed mass matrix: an M-orthogonal projection, G^T of the result = the Poisson solve's residual), twice -
  the second pass takes G^T f from the first solve's 1e-12 to round-off (TEAM 13: 4.89 -> 2.19e-13).
* Why it matters - the 2026-12-14 TEAM 13 failure, reproduced on 211 k unknowns (tests/b10_repro_cg.py): with one pass,
  the gradient part of the Newton loads is a constant 5.9e-10 (absolute) while the loads shrink (2048 -> 158 -> 4.3);
  as soon as CG's target (1e-13 x |b| = 1.6e-11) is below it, CG reaches 1.2e-9 at 2,000 iterations, then |x| grows
  from 3.3e-4 to 7.9e3 and the true residual climbs to 1.2e2 - the same as the failed run's "40000 iterations,
  residual 7.6e+03" (there the target was 1e-11 of the first load and the floor about 1.1e-11). It was not the size.
* Preconditioner: AMS's three levels without its gradient part (beta = 0): l1-Jacobi on the second-order edges, the
  lowest-order edges (interpolation P, Galerkin P^T A P, l1-Jacobi) and the vertex space through Pi. The vertex
  operator: Hiptmair-Xu's vector Laplacian weighted by the reluctivity (one scalar P1 Laplacian per component,
  SuperLU) instead of AMS's Galerkin Pi^T A1 Pi - measured on S1: 58 against 53 CG iterations, but 0.6 M instead of
  12.1 M fill entries (setup 0.6 s against 4.0 s); on the coarse TEAM 13's 50 k vertex unknowns the Galerkin factor
  would grow to roughly 240 M entries (~2.9 GB, extrapolated with the N^1.5 growth of a 3-D factorisation - not run).
  Additive cycle (the CG preconditioner) - on the coarse TEAM 13 it beat the multiplicative one: 85 against 102 s.

Measured on the coarse TEAM 13 (whole model, 33,772 second-order tetrahedra, 211,468 unknowns, the same mesh for all;
Newton to 1e-8 of the load):
| Solver | CG iterations (start + Newton steps) | CG time | total | peak memory |
|---|---|---|---|---|
| before (Jacobi CG to 1e-8, residual-norm line search) | 1,918 + 1,539 / 1,578 / 1,609 / 1,559 / 1,546 / 1,497 ... (residual 2.1e-3 after 7 steps, not converged) | ~33 s per solve | - | 962 MB |
| Jacobi CG, energy line search, inexact Newton | 1,528 + 587 ... 1,024 (8 steps, 6,848 in all) | 128 s | 163 s | 593 MB |
| AMS, multiplicative | 139 + 49 ... 85 (635 in all) | 49 s | 102 s | 635 MB |
| AMS, additive (shipped) | 229 + 88 ... 143 (1,089 in all) | 37 s | 85 s | 635 MB |
The three new runs give the same 25 search-coil values to 5e-12 (relative).

Elmer's linear solver on the same coarse TEAM 13 (217,038 second-order edge unknowns, 3 nonlinear iterations to
compare, linear tolerance 1e-9; ElmerSolver ran on one core whatever OMP_NUM_THREADS said - CPU time = wall time):
* CG + Diagonal (Jacobi): 538 / 707 / 631 iterations, 77.7 s for the three solves;
* BiCGStab(4) + None (the B10 default): 24.7 s for the first solve (CG + Diagonal: about 22 s for its 538);
* BiCGStab(4) + ILU0: had not finished the three solves after 6 min (stopped) - ILU's set-up and serial triangular
  solves cost more than they save here (Elmer's manual, section 6 above: "None may give better performance than the
  standard ILU preconditioners").

### Elmer's element-by-element B was averaged within each body (found 2026-12-14, fixed)

URL: https://github.com/ElmerCSC/elmerfem/blob/devel/fem/src/modules/ResultOutputSolve/VtuOutputSolver.F90 (Elmer
source, the VTU writer of ResultOutputSolver)

* `DG = GetLogical( Params,'Discontinuous Galerkin',GotIt)`
* `DoAve = GetLogical( Params,'Average Within Materials', GotIt)` / `IF(.NOT. GotIt) DoAve = .TRUE.`
* with DG set and elemental fields present, `AverageBodyFields(Mesh)` is called (unless the keyword is false), and the
  elemental fields are then written per element node with the averaged values.

How it showed: on TEAM 13 (coarse half model) Elmer and FEniCSx agreed to 0.03 % at 22 of the 25 search coils but
Elmer was 19 % low at No. 18 and 19 - the two sections at the channel corner, where the flange's x-directed and the
side's z-directed fields meet: averaged over the elements around a corner node, perpendicular fields cancel. The test
that settled it (first-order Y1, where the exact B is constant per element): Elmer's "elemental" B was not constant
inside its elements (relative spread up to 1.94) and differed from FEniCSx's element values by a median 25 %, but it
equalled FEniCSx's element values averaged over the elements sharing each node within the body to a median 0.13 %.
(Second order, Y1: Elmer's B was not linear inside its elements - median 3 % - while the curl of a second-order edge
field is linear.) The integral outputs (energy, forces, B at probes in smooth fields, the bodies' mean |B|) were hardly
affected, which is why the B10 benchmarks agreed; corner values were. The adapter now writes `Average Within
Materials = False` in its result-output solver.

## 8. Symmetry planes

URLs: https://www.comsol.com/blogs/exploiting-symmetry-simplify-magnetic-field-modeling (COMSOL blog);
https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.045.html (COMSOL AC/DC Module User's
Guide, "Perfect Magnetic Conductor")

* "Use Magnetic Insulation to cut perpendicular to J and parallel to B." - our 'tangential' plane (B along it): n x A
  held, like the outer sphere.
* "Use Perfect Magnetic Conductor to cut perpendicular to B and parallel to J." and "The Perfect Magnetic Conductor
  boundary condition n × H = 0 is a special case of the surface current boundary condition", "It imposes symmetry for
  electric fields and electric currents." - our 'normal' plane (B normal to it): the natural condition of the
  A-formulation (nothing held).
* The blog on the current: with Perfect Magnetic Conductor it is important "to divide the applied current in half when
  a current excitation is used." - our coils keep the whole model's current density J0 = NI / (the whole winding
  section), so the half section that is meshed carries NI / 2.

Our derivation of the mirror rules (mag3d.B_at, force): for a mirror sigma and mirror-symmetric currents
J(sigma x) = sigma J(x), B (an axial vector) satisfies B(sigma x) = -sigma B(x) - on the plane B is normal; for reversed
currents B(sigma x) = +sigma B(x) - on the plane B is tangential. Forces are quadratic in B: the mirror half of a body
cut by the plane carries the mirror image of its force, so F = F_half + sigma F_half; the energy doubles per plane.
TEAM 13: the coil's mid-plane z = 0 is a 'normal' plane (J azimuthal, symmetric in z; the steel symmetric in z).
The problem's 180-degree rotation about z is a symmetry too, but not a mirror one (no plane through the axis maps the
channels onto themselves), so only z = 0 is used: half the model.
