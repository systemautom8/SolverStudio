# Plasticity together with large deflection (plan item B4, 2026-12-14)

Sources for `tests/bench_nl_plastic_large.py` and the finite-strain J2 model in
`solverstudio/modules/structural/fenicsx_nl.py`.

## S1. CalculiX: *PLASTIC with NLGEOM (CalculiX 2.21 manual, section 6.8.8)

URL: http://www.dhondt.de/ccx_2.21.pdf (read 2026-12-14), section 6.8.8 "Incremental (visco)plasticity:
multiplicative decomposition", verbatim:

> "The implementation of incremental plasticity for nonlinear geometrical calculations in CalculiX follows the
> algorithms in [89] and [90] and is based on the notion of an intermediate stress-free configuration. The
> deformation is viewed as a plastic flow due to dislocation motion followed by elastic stretching and rotation of
> the crystal lattice. This is synthesized by a local multiplicative decomposition of the deformation gradient
> F = FeFp"

> "In the present implementation, the elastic response is isotropic and is deduced from a stored-energy function
> (hyperelastic response). Furthermore, the plastic flow is isochoric (the volume is conserved) and the classical
> von Mises-Huber yield condition applies."

> "The hardening curve should yield the von Mises true stress versus the equivalent plastic logarithmic strain"

References [89], [90] of the manual: "Simo, J.C., A framework for finite strain elastoplasticity based on maximum
plastic dissipation and the multiplicative decomposition: Part I. Continuum ..." and "... Part II: computa[tional
aspects]" (Simo 1988).

Section 6.8.9 (same URL), small strain: "The implementation of incremental plasticity for linear geometrical
calculations in CalculiX follows the algorithms in [23], section 5.3 and is based on an additive decomposition of
the strain tensor into an elastic and a plastic part. In CalculiX, it is used in the absence of the NLGEOM parameter
on the *STEP card."

So CalculiX with NLGEOM: multiplicative J2 (Simo 1988), hyperelastic elastic part, plastic strain = equivalent
plastic logarithmic strain (PEEQ), stress output = Cauchy (true) stress. The adapter's *PLASTIC table
(sy at 0, sy + H at 1) is read as true stress against plastic log strain.

## S2. FEniCSx: multiplicative J2 with logarithmic elastic strain and the exponential map

Ansys Mechanical APDL Material Reference, 4.7 Finite-Strain Plasticity,
URL: https://ansyshelp.ansys.com/public/views/secured/corp/v252/en/ans_mat/finitestrainplas.html (read 2026-12-14):

> "The multiplicative decomposition assumes the existence of a local unstressed intermediate configuration"

> "by using exponential mapping for the flow rule" ... "by introducing logarithmic strains" ... "the classical
> small-strain closest point return-mapping algorithm" [can be used for large-strain models]

> "this yield condition is expressed in terms of Kirchhoff stress."

Reference listed there: Simo, "Algorithms for static and dynamic multiplicative plasticity that preserve the
classical return mapping schemes of the infinitesimal theory" (CMAME 1992).

Which stress the hardening curve refers to: Ansys (above) writes the yield condition in Kirchhoff stress; CalculiX
(S1) says its curve is "von Mises true stress versus the equivalent plastic logarithmic strain". Measured on P1
(a uniform bar): CalculiX's output satisfies true von Mises = sigma_y + H PEEQ to 5 digits at 20, 100 and 400
increments (966.73 / 973.93 / 975.43 MPa against 250 + 2020.2 x 0.35478 / 0.35835 / 0.35909), i.e. CalculiX yields on
the true (Cauchy) stress. FEniCSx was first written with the Kirchhoff yield (P1: 44.3413 mm, exact for that model
to 5 digits) and then switched to the true stress, so that both solvers read the user's curve the same way.

What fenicsx_nl.py implements (per quadrature point, state Cp^-1 and alpha):
1. trial elastic left Cauchy-Green tensor be_tr = F Cp^-1_n F^T; principal values w_i, vectors n_i;
2. trial logarithmic elastic strains e_i = 1/2 ln w_i; Kirchhoff tau_i = K tr(e) + 2 mu dev(e)_i (Hencky);
   J = exp(tr e) (= det F: the plastic flow keeps the volume);
3. von Mises on the true stress: q = sqrt(3/2) |dev tau|, f = q / J - (sigma_y + H alpha); if f > 0:
   dgamma = f / (3 mu / J + H) (J is not changed by the deviatoric return), dev e scaled by 1 - 3 mu dgamma / q
   (the small-strain radial return in principal log strains), alpha += dgamma;
4. tau = sum tau_i n_i n_i, P = tau F^-T (first Piola-Kirchhoff, total Lagrangian weak form int P : grad v dX);
5. committed state: be = sum exp(2 e_i) n_i n_i, Cp^-1 = F^-1 be F^-T;
6. tangent dP/dF by forward differences (step 1e-7) of steps 1-4, all nine perturbations in one vectorised call
   (Newton: 5-6 iterations per plastic increment to 1e-9 of the first residual, P1 log).

Measures: FEniCSx - Hencky elastic strain, Kirchhoff stress from it, yield on the Cauchy stress sigma = tau / J,
output Cauchy von Mises and alpha = equivalent plastic logarithmic strain. CalculiX (S1) - multiplicative (Simo
1988), its hyperelastic elastic part, output Cauchy stress and PEEQ (equivalent plastic logarithmic strain). The two
elastic laws differ only at second order in the elastic strain (here <= 0.01); the plastic parts are the same J2
flow on the true stress.

## S3. Exact uniaxial answer (P1), derived

Uniaxial stress along the bar, lateral faces free (rollers on two symmetry planes only).
Hencky elasticity: axial elastic log strain tau / E, lateral -nu tau / E (tau = Kirchhoff stress); plastic flow
isochoric (S1: "the plastic flow is isochoric"), plastic axial log strain alpha, lateral -alpha / 2; J2 with linear
hardening on the true stress: sigma = sigma_y + H alpha. Axial stretch lambda = exp(tau / E + alpha), lateral
stretch lambda_t = exp(-nu tau / E - alpha / 2), J = lambda lambda_t^2 = exp((1 - 2 nu) tau / E), tau = J sigma.
Force F = sigma A = sigma A0 lambda_t^2 = tau A0 / lambda (for any isotropic elastic law with isochoric plastic flow).
Under the dead force F: solve tau(sigma) A0 / lambda(sigma) = F for sigma (Brent; unique below the Considere point).
P1 numbers (E 200 GPa, nu 0.3, sigma_y 250 MPa, Et 2 GPa -> H = 2020.2 MPa, A0 100 mm^2, L 100 mm, F 68 kN):
sigma 977.777 MPa, tau 979.694 MPa, lambda 1.440727, end displacement 44.0727 mm, alpha 0.360249.
The small-strain (additive) answer, engineering stress 680 MPa, would be 100 (0.0034 + 0.21285) = 21.625 mm: the
finite-strain answer is about twice as large.

## S4. Elastic-plastic cantilever with a large tip deflection (P2)

Moment-curvature law of a rectangular section, elastic-perfectly plastic material. B. T. Rosson, "Teaching
Inelastic Deformation Using Closed-Form Reduced Rigidity Equations", ASEE Annual Conference 2015 (paper ID #11215),
URL: https://peer.asee.org/23551.pdf (read 2026-12-14), verbatim:

> "For rectangular cross-sections, with a depth, h, and width, b, the plastic moment Mp = 1.5My. The yield moment
> is the condition that just produces yield stress, y, at the top and bottom of the beam, and the plastic moment
> is the condition that produces yield stress over the full depth of the beam."

> "the reduced flexural rigidity EIep at the location of elasto-plastic moment Mep is given by the following
> closed-form expression. EIep = ( Mep / My sqrt(3 - 2 Mep / My) ) EI (1)"

> "Recognizing that plane sections remain plane after bending, even after a portion of the beam's cross-section
> has yielded, the following relationship for the curvature of the beam is given as phi = Mep / EIep = M1 / EI (A.1)"

Hence kappa / kappa_y = 1 / sqrt(3 - 2 M / My), i.e. M = 1.5 My (1 - (kappa_y / kappa)^2 / 3).
With linear hardening (tangent modulus Et beyond yield; plane sections, uniaxial fibres, elastic core
c = eps_y / kappa) the same integration gives (derived here, reduces to (1) for Et = 0):
M = 2 b [ E kappa c^3 / 3 + (sigma_y - Et eps_y)(h^2 / 4 - c^2) / 2 + Et kappa (h^3 / 8 - c^3) / 3 ].
Elastica (inextensible, unshearable beam, dead tip load P along -y, root clamped along +z):
theta'(s) = kappa(M(s)), M(s) = P (z_tip - z(s)), y' = sin theta, z' = cos theta; RK4 with 4000 steps and a
fixed-point shooting on z_tip. The loading is proportional and every section's moment increases monotonically with
P (checked in 35 load steps), so the path-independent (deformation) law above is exact for the incremental
plasticity. The integrator reproduces the elastic elastica of Bisshopp & Drucker for P L^2 / EI = 1
(v/L 0.30172, u/L 0.05643; the values used by tests/bench_nonlinear.py N2) to 5 digits.
P2 case: L 100, b = h = 4 mm, E 10 GPa, nu 0.3, sigma_y 100 MPa, Et 1 GPa, P 18 N -> v/L 0.31043,
u/L 0.05754, root moment 1.590 My (above the perfectly-plastic 1.5 My), yielded over the root 35 mm.

## Searched and not used

* NAFEMS geometric + material nonlinearity benchmarks: reference values not openly available (NAFEMS sells them).
* Cook's membrane, elastic-plastic (Simo & Armero 1992 material: E 206.9, nu 0.29, sigma_y0 450 MPa, ...): the open
  source found (Abbas, Ern, Pignet, arXiv 1901.04480, https://arxiv.org/pdf/1901.04480, section 4.2) gives the point-A
  displacement only as a convergence plot ("The vertical displacement of the point A versus the number of degrees of
  freedom is plotted in Fig. 5b"), no number that can be quoted; plane strain with nearly incompressible plastic
  flow also locks plain quadratic tetrahedra ("The conforming Q1, T2 and Q2 methods with full integration ... are
  known to present volumetric locking due to plastic incompressibility", same paper section 4).
* Necking bar (Simo): published as load-displacement curves only, mesh-dependent localisation.
* Large-deflection elastic-plastic cantilever papers (Acta Mech. Sinica 1986, "The complete process of large
  elastic-plastic deflection of a cantilever"; Int. J. Non-Linear Mech.): paywalled.
