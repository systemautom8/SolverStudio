# Research notes: vibro-acoustics (close-out item C9, 2026-12-13)

Every formula and published number the Vibro-acoustics study and `tests/bench_vibroacoustics.py` rely on, with a
verbatim quote and its URL. Quotes from PDFs were taken from the text layer of the file at the URL (PyMuPDF), so a
few symbols are as the text layer gives them (e.g. "5" for "=" in the 2003 JASA layout, "2" for a minus sign).

## 0. Governing equations (sources)

* Elasticity (structure). Wikipedia, "Linear elasticity", https://en.wikipedia.org/wiki/Linear_elasticity:
  "μui,jj+(μ+λ)uj,ij+Fi=ρ∂ttui" (Navier-Cauchy, isotropic, homogeneous) and "σij=λδijεkk+2μεij"; "G = E/2(1+ν)".
  (λ = E ν / ((1 + ν)(1 - 2ν)) is the standard companion of G = μ; used in both solvers' forms.)
* Fluid. Wikipedia, "Acoustic wave equation", https://en.wikipedia.org/wiki/Acoustic_wave_equation: linearised
  momentum "ρ0u~t+p~x+ρ0u0u~x=0" (u0 = 0 here: grad p = -rho0 du/dt), and "∇2p−1c2∂2p∂t2=0", where "c is the speed
  of sound". With e^{iwt}: Helmholtz  lap p + k^2 p = 0, k = w / c, and on a boundary dp/dn = -rho w^2 ... see section 1.
* Plates. Wikipedia, "Kirchhoff–Love plate theory", https://en.wikipedia.org/wiki/Kirchhoff%E2%80%93Love_plate_theory:
  flexural rigidity for a plate of thickness H "D = H³E / [12(1 − ν²)]", free vibration "D∇²∇²w = −2ρh ∂²w/∂t²"
  (2h = H: the mass per area is rho H).
* C0 interior penalty plate (FEniCSx solver). DOLFINx demo "Biharmonic equation",
  https://docs.fenicsproject.org/dolfinx/main/python/demos/demo_biharmonic.html: "a \(\mathcal{C}^0\)-interior penalty
  method", "instead of using a broken (discontinuous) finite element space for the unknown \(u\), we use a continuous
  space", interior-facet terms "- \left<\Delta u \right>[\!\![ \nabla v ]\!\!]", "- [\!\![ \nabla u ]\!\!] \left<\nabla^{2}
  v \right>", "+ \frac{\beta}{h_E} [\!\![ \nabla u ]\!\!] [\!\![ \nabla v ]\!\!]", jump "[\!\![ w ]\!\!] = w_{+} \cdot
  n_{+} + w_{-} \cdot n_{-}", "\beta \ge 0\) is a penalty parameter and \(h_E\) is a measure of the cell size".
  SolverStudio uses the same structure with the plate's moment tensor M(w) = D((1 - nu) grad grad w + nu lap w I) in
  place of lap (so the Poisson term of a simply supported edge is right), beta = 8 D (P2), h = average cell diameter.
* Morley plate (scikit-fem solver): `skfem.ElementTriMorley` (scikit-fem 12.0.2, the non-conforming quadratic
  Kirchhoff triangle: vertex values and edge normal slopes); scikit-fem's example list,
  https://scikit-fem.readthedocs.io/en/latest/listofexamples.html: "This example solves the biharmonic Kirchhoff plate
  bending problem." Bending energy D ((1 - nu) hess w : hess v + nu lap w lap v).

## 1. Coupled formulation (u-p), derived

Time-harmonic e^{iwt}. On the wet face, n_s is the unit normal out of the structure (into the fluid).
* Fluid momentum (section 0): grad p = -rho0 dv/dt = rho0 w^2 u  ->  dp/dn_s = rho0 w^2 (u . n_s) on the wet face; with
  the fluid's own outward normal n_f = -n_s: dp/dn_f = -rho0 w^2 (u . n_s).
* Fluid weak form (divided by rho0): int grad p . grad q / rho0 - (w^2 / (rho0 c^2)) int p q - int (dp/dn_f) q / rho0 = 0,
  so the wet face adds + w^2 int (u . n_s) q:  (H - w^2 Q) p + w^2 C u = 0 with C = int q (u . n_s).
* Structure: the fluid pushes the wet face with the traction -p n_s:  (K - w^2 M) u + C^T p = F.
* Plate on a fluid face: deflection w along n_p (into the fluid): (K_p - w^2 M_p) w + C_p^T p = F_p, C_p = int q w.
* Faces vibrating with a given normal velocity v (into the fluid): dp/dn_f = i w rho0 v -> right side i w v int q.
* Anechoic (plane-wave) face: dp/dn = -i k p -> + (i w / (rho0 c)) int p q. Open space (first-order spherical radiation
  condition, exact for an outgoing monopole p = A e^{-ikr}/r, whose dp/dr = -(ik + 1/r) p): + (i w / (rho0 c)) int p q
  + (1 / rho0) int p q / R, R = distance from the radiation centre.
* Radiated power through those faces: the normal velocity there is v_n = -(1/(i w rho0)) dp/dn, and Re[p conj(v_n)] =
  |p|^2 / (rho0 c) for both conditions (the 1/R term is reactive), so W = 1/2 int |p|^2 / (rho0 c) dS.
* Coupled modes: K x = w^2 M x with K = [[K_s, C^T], [0, H (+G)]], M = [[M_s, 0], [-C, Q]] (non-symmetric pencil);
  shift-and-invert (shift -(2 pi 1 Hz)^2), ARPACK through SciPy. A closed rigid cavity has the solution w = 0 with a
  uniform pressure and the structure's static deflection under it: it is the u-p formulation's spurious zero
  eigenvalue and is skipped (|lambda| < 1e-8 of the largest found).

## 2. Piston / column benchmarks (V1, V2) - exact equations derived

1-D, base fixed (u = 0 at x = 0), elastic layers, then a fluid column of length L_f closed by a rigid wall.
* Fluid column: p = B cos(k_f (x - L)), u_f = (1/(rho_f w^2)) dp/dx; at the piston (x = L - L_f):
  p = u rho_f c_f w cot(k_f L_f) (u = piston displacement into the fluid).
* Elastic layer (E, rho, thickness h, k = w / sqrt(E / rho)): [u; sigma]_top = [[cos kh, sin kh / (E k)],
  [-E k sin kh, cos kh]] [u; sigma]_bottom (from u = a cos kx + b sin kx, sigma = E du/dx). Transfer matrices are
  multiplied from the base (u = 0, sigma = 1).
* Interface: sigma_top = -p. Exact coupled equation:  sigma_top + rho_f c_f w cot(k_f L_f) u_top = 0 (bench: multiplied
  by sin(k_f L_f), no poles).
* One layer (V1): Z_s cot(k_s L_s) + Z_f cot(k_f L_f) = 0, Z = rho c (since E k_s = rho_s c_s w).
* Ideal piston (rigid mass m per area on a massless spring s per area, V2 printout): s - m w^2 + rho_f c_f w cot(k L) = 0
  - the long-wave limit of the layered equation (E k cot(kh) -> E/h - rho h w^2 / 3 ...). V2 scores the layered
  equation (exact for the modelled spring + mass layers); the ideal-piston roots are printed beside it (197.539 vs
  197.283 Hz: the spring layer's own mass).
* With nu = 0 and rollers on the side faces, the 3-D model is exactly 1-D (no lateral Poisson coupling); the fluid's
  side walls are rigid (natural condition).

## 3. Baffled circular piston (V3)

R. M. Aarts, A. J. E. M. Janssen, "Approximation of the Struve function H1 occurring in impedance calculations",
J. Acoust. Soc. Am. 113(5), 2635-2637 (2003), doi 10.1121/1.1564019; PDF https://nuhagphp.univie.ac.at/janssen/data/p124.pdf:
"For a bafﬂed piston the ratio of the force amplitude to the normal velocity amplitude, termed the piston mechanical
radiation impedance, is given by Zm5 2ivr 2p E E E E R21eikR dxs dys dx dy." ... "performed by Rayleigh ~1896, §302!
and further elaborated in Pierce ~1989!, with the result Zm5rcpa2@R1~2ka!2iX1~2ka!#," "where R1~2ka!512 2J1~2ka! 2ka ~3!
and X1~2ka!5 2H1~2ka! 2ka ~4! are the real and imaginary part of the radiation impedance, respectively. In Eqs. ~2!–~4!,
a is the piston radius, k is the wave number v/c, c is the speed of sound, J1 is the ﬁrst-order Bessel function of the
ﬁrst kind ... and H1(z) is the Struve function of the ﬁrst kind".
(Text layer: "5" is "=", "2" before iX1 is "−", "~ !" are brackets.) Their kernel e^{ikR} is the e^{-iwt} convention, so
with SolverStudio's e^{iwt}: Z_m = rho c pi a^2 [R1(2ka) + i X1(2ka)], R1 = 1 - 2 J1(2ka)/(2ka), X1 = 2 H1(2ka)/(2ka)
(scipy.special.j1, struve(1, .)). Force on the piston = Z_m U; power W = 1/2 Re(Z_m) U^2 = 1/2 rho c pi a^2 R1 U^2.

R. M. Aarts, A. J. E. M. Janssen, "Sound radiation quantities arising from a resilient circular radiator",
J. Acoust. Soc. Am. 126(4), 1776-1787 (2009); author's PDF https://nuhagphp.univie.ac.at/janssen/data/p175.pdf, Eq. (1):
"The radiated pressure is given by Rayleigh’s integral2,26 as p(r, t) = iρ0ck 2π eiωt Z S v(rs) e−ikr′ r′ dS ,"
"where ρ0 is the density of the medium, c is the speed of sound in the medium, k = ω/c is the wave number and ω is the
radial frequency of the vibrating surface S for which a disk of radius a in an inﬁnite baﬄe is taken."
* On the axis (uniform v = U): r' = sqrt(z^2 + s^2), dS = 2 pi s ds, dr' = s ds / r', so
  p = i rho c k U int_z^{sqrt(z^2+a^2)} e^{-ikr'} dr' = rho c U (e^{-ikz} - e^{-ik sqrt(z^2+a^2)}),
  |p| = 2 rho c U |sin(k (sqrt(z^2 + a^2) - z) / 2)| (derived from the quoted Eq. 1).
* Directivity ring (r = 200 mm, 0-90 deg): the quoted Eq. (1) integrated numerically (Gauss-Legendre 80 x 160 over the
  disc) - exact to the quadrature (converged to < 1e-6 relative).
* Model: quarter of a hemisphere (two symmetry planes and the baffle plane are rigid = the natural condition), the piston
  is a quarter disc face with the given velocity; force and power x 4.

## 4. Pulsating sphere (V4) and the fluid-loaded elastic shell (V5)

W. P. Rdzanek, "Sound Radiation of a Pulsating Sphere in the Outlet of a Hard/Soft Semi-Spherical Cavity in a Flat
Screen", Archives of Acoustics 41(1), 75-86 (2016), doi 10.1515/aoa-2016-0008;
https://www.czasopisma.pan.pl//Content/101329/PDF/aoa-2016-0008.pdf: "The Neumann/Dirichlet boundary problem is
considered for a pulsating rigid sphere of radius a." with "p(r, θ, t) = p(r, θ) exp(−iωt)" and Eq. (8):
"p1(r, θ) = −i̺ 0cv0 h(1) 0 (kr) h(1) ′ 0 (ka) + ∞ X n=0 Anz(1) n (kr, ka)Pn(cos θ)" - the first term is the free-field
pulsating sphere (the A_n are the cavity's scattering terms; none in free space).
* With h0(1)(x) = -i e^{ix}/x: p = rho c v0 (a/r) (ika / (1 - ika)) e^{ik(r-a)} in their e^{-iwt}; in e^{iwt}:
  p(r) = rho c U (a/r) (i ka / (1 + i ka)) e^{-ik(r-a)} (derived), |p| = rho c U (a/r) ka / sqrt(1 + (ka)^2).
* Power: W = 1/2 |p(r)|^2 / (rho c) 4 pi r^2 = 2 pi a^2 rho c U^2 (ka)^2 / (1 + (ka)^2) (derived).
* Elastic shell (V5, derived from section 0): radial motion u(r) e^{iwt} of an isotropic sphere satisfies
  (lambda + 2 mu) d/dr (1/r^2 d(r^2 u)/dr) + rho w^2 u = 0 (Navier-Cauchy with u = u(r) e_r), whose solutions are the
  spherical Bessel functions u = A j1(K r) + B y1(K r), K = w / c_L, c_L = sqrt((lambda + 2 mu) / rho);
  sigma_rr = (lambda + 2 mu) du/dr + 2 lambda u / r. Fluid outside: p = C h0^(2)(k r) (h0^(2) = j0 - i y0, outgoing for
  e^{iwt}). Conditions: sigma_rr(a) = -P (internal pressure), sigma_rr(b) = -p(b), rho_f w^2 u(b) = dp/dr(b) (section 1).
  3 x 3 complex linear system (scipy.special.spherical_jn / spherical_yn with derivative=True), power
  W = 1/2 Re[p(b) conj(i w u(b))] 4 pi b^2.
* Models: an eighth (octant), symmetry planes rigid for the fluid and rollers for the shell; power x 8.

## 5. Published cavity-backed plate (V6)

J. Liao, H. Zhu, J. Hou, S. Yuan, "Study on Acoustic Characteristics of a Flexible Plate Strongly Coupled with
Rectangular Cavity", Shock and Vibration, vol. 2021, Article ID 5565136 (open access, CC BY),
https://doi.org/10.1155/2021/5565136 ; PDF read: https://pdfs.semanticscholar.org/26f6/1733081c5f633fe951237ff331f442e3ca24.pdf
* "A water-ﬁlled cavity bounded by a simply supported plate is considered as an analysis model which has been studied
  in Ref [21]. The speciﬁc parameters of the plate-cavity system are shown in Table 1."
* Table 1: "Cavity Length (m) 0.29 Width (m) 0.35 Depth (m) 0.14 Water density (kg · m−3) 1000 Sound velocity (m · s−1)
  1500 Plate Length (m) 0.29 Width (m) 0.35 Tickness (m) 0.0015 Poisson’s ratio 0.3 Young’s modulus (Pa) 7.2 × 1010
  Mass density (kg · m−3) 2700"
* Table 2 ("The ﬁrst eight natural frequencies of the strongly coupled plate-cavity system"), converged row
  12 x 12 x 12 / 14 x 14: "33.547 46.578 78.570 84.757 125.018 137.218 160.962 172.166"; "FEM 33.509 46.513 78.413 84.577
  124.670 136.810 160.420 171.570"; "Ref [21] 33.574 46.596 78.608 84.102 124.680 137.112 161.082 172.334".
  (The bench uses 78.571, the 10 x 10 x 10 / 14 x 14 value; the 12 x 12 x 12 / 14 x 14 row gives 78.570 - 0.001 % apart.)
* "Te plate has the same length and width as the cavity and is coupled to it at the top surface of the cavity."

## 6. Implementation notes and what was measured

* Mesh: one conformal mesh (Gmsh OCC fragment of the bodies, `geometry["fragment"]`); new part kind `shell_sphere`
  and the option `geometry["enclose"] = {"radius"}` (a fluid sphere imprinted around the model, body named
  "Fluid (around the model)", its outer face radiating automatically).
* Plates live on a fluid face's own triangles, split 4^n times (default n = 2) for the bending waves; the fluid's P2
  trace is interpolated exactly onto the nested plate triangles (a quadratic restricted to a sub-triangle is
  quadratic). Morley converges from below, C0-IP from above: on the Liao case at n = 1/2/3 the 8 frequencies were
  -0.7..-1.9 % / -0.16..-0.36 % / -0.03..+0.05 % (Morley) and +0.2..+0.9 % / +0.07..+0.38 % / +0.03..+0.24 % (C0-IP).
* Sparse LU: SuperLU in symmetric mode on the matrix scaled to a unit diagonal (diag_pivot_thresh 1e-3, minimum degree
  on A + A^T) plus one refinement step: the u-p blocks differ by ~10 orders of magnitude and plain partial pivoting
  destroyed the fill-reducing order (plate cavity: > 100 s -> 7 s per factorisation, same frequencies to 6 digits).
  scikit-fem's unknowns are put in Cuthill-McKee node order (7467-dof radiation model: 39 s -> 9 s).
* The two solvers use the same element order (P2) on the same quadratic mesh for the fluid and the solid, so where no
  plate is involved they agree to ~1e-6 (V1, V3, V4, V5): their agreement proves two independent assemblies, the exact
  answers measure the discretisation. With plates the elements differ (Morley vs C0-IP) and the two bracket the answer.
