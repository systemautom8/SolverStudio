# Full-wave electromagnetics on CAD (close-out C7): sources, formulas, published values

Every constant, formula and published value the full-wave study relies on, with a verbatim quote and where it is
from (fetched 2026-12-13). Code: `solverstudio/modules/fullwave/` (fw_core.py, fullwave.py, fx_fullwave.py,
run_elmer_fw.py, fwmesh.py, exact.py); benchmark `tests/bench_fullwave.py`; GUI `solverstudio/gui/fullwave_ws.py`,
`tests/gui_smoke_fullwave.py`.

## 1. Constants

* Vacuum permeability, NIST (https://physics.nist.gov/cgi-bin/cuu/Value?mu0): "1.256 637 061 27 x 10-6 N A-2",
  "Standard uncertainty: 0.000 000 000 20 x 10-6 N A-2", "Source: 2022 CODATA". The speed of light 299 792 458 m/s is
  exact by definition of the metre; eta0 = mu0 c and eps0 = 1 / (mu0 c^2) are computed from these two (fw_core.py).

## 2. The equation and Elmer's VectorHelmholtz module (the second solver)

Source: Elmer's own code, `fem/src/modules/VectorHelmholtz.F90`
(https://raw.githubusercontent.com/ElmerCSC/elmerfem/devel/fem/src/modules/VectorHelmholtz.F90):

* What it solves: "Solve the time-harmonic Maxwell equations using the curl-curl equation at a relatively high
  frequency using curl-conforming edge elements."
* Bulk terms: "! the mu^-1 curl E . curl v", "! the term \omega^2 \epsilon E.v", conductivity "STIFF(i,j) = STIFF(i,j)
  - im * Omega * Cond * SUM(WBasis(q,:) * WBasis(p,:)) * weight" (the sign of the conduction term is that of the
  exp(-i omega t) convention, which SolverStudio uses inside both solvers; S-parameters are conjugated to the
  engineering exp(+j omega t) convention for display).
* Robin boundary terms (ports, absorbing boundary, metals): "STIFF(p,q) = STIFF(p,q) - muinv * B *
  SUM(WBasis(i,:)*WBasis(j,:)) * weight" and "FORCE(p) = FORCE(p) - muinv * SUM(L*WBasis(i,:)) * weight", with
  `B = ListGetElementComplex( ElRobin_h, ...)` ("Electric Robin Coefficient") and `L = MagLoad + ...` ("Magnetic
  Boundary Load"). In words: n x curl E + B E_t = L on the boundary (n outward). fx_fullwave.py assembles the same
  terms with the same sign (A = K - k0^2 M_eps - B G).
* Absorbing boundary: "B = im * rob0 * SQRT( epsr / mur )" with "rob0 = Omega * SQRT( eps0 / mu0inv )", i.e.
  B = i k (first order). SolverStudio gives Elmer the same B explicitly as an Electric Robin Coefficient.
* Good conductor (surface impedance, Leontovich): "SurfImp = CMPLX(1.0_dp, -1.0_dp, KIND=dp) * SQRT(omega/(2.0_dp *
  Cond * muinv))" and "B = im * (omega/muinv) / SurfImp" - in SI units B = i omega mu0 / Zs = i k0 eta0 / Zs,
  Zs = (1 - i) sqrt(omega mu0 / (2 sigma)) (fullwave.surface_B; given to Elmer as a number).
* Eigen analysis: "! Currently the eigenvalue problem is implemented for a combination of Dirichlet and homogeneous
  Neumann BCs" and "CALL Fatal(Caller, 'Eigenvalue problem does not support electric conductivity')". Consequence in
  SolverStudio: Elmer's eigen solve gives the lossless resonances; the Q of a lossy cavity is found from Elmer's own
  driven solves next to each resonance (run_elmer_fw._pole: a current source, four wavenumbers within 1e-4, the
  complex pole of the response). The Windows Elmer build (v9.0) does not know `Use Lagrange Multiplier`,
  `Eigen System Sorting`, and its CalcFields gives no eigenmode fields (found 2026-12-13): the gradient null space is
  filtered out by value, and mode fields are shown from FEniCSx.
* Waveguide port, Elmer's own test `fem/tests/VectorHelmholtzWaveguide/waveguide.sif`
  (https://raw.githubusercontent.com/ElmerCSC/elmerfem/devel/fem/tests/VectorHelmholtzWaveguide/waveguide.sif):
  "$ kc = n*pi/a", "$ beta0 = sqrt(k0^2-kc^2)", "Electric Robin Coefficient im = Real $ beta0" and
  "Magnetic Boundary Load 2 = Variable Coordinate 1 / Real MATC "-2*beta0*k0/kc*sin(kc*tx)"". SolverStudio: B = i beta
  and L = 2 i beta a e0 for an incident mode of amplitude a (derivation: for e0 exp(i gamma n.r), n x curl = -i gamma e0,
  so the incoming wave (gamma = -beta) gives n x curl + i beta = 2 i beta, the outgoing one 0). Checked: a matched WR-90
  line gives |S21| = 0.99991, |S11| = 1.5e-4, phase of S21 within 1.4e-4 rad of exp(i beta L) (2026-12-13).
* Tangential Dirichlet data with a vector (the scattered-field conductor condition), `fem/src/DefUtils.F90`
  (https://raw.githubusercontent.com/ElmerCSC/elmerfem/devel/fem/src/DefUtils.F90), VectorElementEdgeDOFs:
  "VLoad(1,1:n) = GetReal(BC,Name(1:i)//' 1',Lstat,element)" (and ' 2', ' 3'): `E re {e} 1..3` and `E im {e} 1..3`
  set the edge degrees of freedom from a vector field.

## 3. Port modes

* TE10 of a rectangular guide: cut-off k_c = pi / a and beta = sqrt(k0^2 eps_r - k_c^2) (the Elmer test above);
  transverse field e0 = sqrt(2 / (a b)) sin(pi s / a) along the short side (normalised so that the integral of
  |e0|^2 over the port is 1); wave impedance Z_TE = eta0 k0 / beta. TEM of a coaxial line: e0 = r_hat / (r sqrt(2 pi
  ln(ro / ri))), beta = k0 sqrt(eps_r), Z = eta0 / sqrt(eps_r) (characteristic impedance 60 ln(ro/ri) / sqrt(eps_r)
  ohm). S_ji = (b_j / sqrt(Z_j)) / (a_i / sqrt(Z_i)) (power waves).
* A dielectric block filling the guide (bench W2): two interfaces of reflection r = (Z1 - Z0) / (Z1 + Z0) and the
  multiple-reflection sums S11 = r (1 - e^{-2j b1 t}) / (1 - r^2 e^{-2j b1 t}), S21 = (1 - r^2) e^{-j b1 t} /
  (1 - r^2 e^{-2j b1 t}) - the transmission-line result of each block being a matched line section.
* Not found online in a readable, non-archive form (dropped): published S-parameters of an inductive iris in WR-90 -
  Marcuvitz' Waveguide Handbook is only on archive.org (excluded), the 1962 IRE paper on mtt.org and NIST J. Res. 72C
  (Lewin 1968, small reflections 0.001-0.01 only) are scans without text, the NRAO memo EDIR 175 refused the
  connection, COMSOL's iris filter page gives no numbers.

## 4. Closed cavities: published values (bench C1-C3)

COMSOL Application Gallery, "Cavity Resonators" (https://doc.comsol.com/6.4/doc/com.comsol.help.models.rf.cavity_resonators/cavity_resonators.html):
"a rectangular cavity of dimensions 0.9 in-by-0.9 in-by-0.4 in;", "a cylindrical cavity of radius 0.48 in and height
0.4 in; and", "a spherical cavity of radius 1.35 cm.", "The cavity walls are assumed to be a good conductor, such as
copper, with an electric conductivity of 5.7·107 S/m" (5.7e7). Table 1 "Results for the TE101 mode of a rectangular
cavity": "Resonant frequency, GHz (Analytic=9.273)", "Q factor (Analytic=7770)"; Table 2 TM010 of the cylinder:
"(Analytic=9.412)", "(Analytic=8065)"; Table 3 TM011 of the sphere: "(Analytic=9.698)", "(Analytic=14594)".
SolverStudio's own closed forms (exact.py) give 9.2732 GHz / 7770.0, 9.4113 GHz / 8064.8 and 9.6972 GHz (the first
zero of [r j1(kr)]', k R = 2.7437) - the same numbers.

## 5. Mie series (bench M0, S1, S2)

* Coefficients and amplitude functions: Bohren & Huffman (their eq. 4.53, 4.74) in exact.py; truncation
  N = x + 4.05 x^(1/3) + 2 (Wiscombe 1979) as quoted in arXiv 2409.01121 (https://arxiv.org/pdf/2409.01121):
  "according to Wiscombe (1979) the following N_max is a suitable choice, namely N_max = x + 4.05·x^(1/3) + 2".
* Published values, miepython's test suite (https://raw.githubusercontent.com/scottprahl/miepython/main/tests/test_mie.py):
  - "# MIEV0 Test Case 2 ... m = complex(0, 100) x = 0.101 ... assert qext == pytest.approx(0.000348, abs=1e-6)"
    (a conducting sphere);
  - "def test_03_bh_dielectric ... m = 1.55 lambda0 = 0.6328 radius = 0.525 ... qext == pytest.approx(3.10543 ...
    qback == pytest.approx(2.92534" (Bohren & Huffman's example);
  - "def test_04_non_dielectric ... m = 1.55 - 0.1j ... qext == pytest.approx(2.86165188243 ... qsca ==
    pytest.approx(1.66424911991 ... qback == pytest.approx(0.20599534080" (m = n - ik there; n + ik in Bohren &
    Huffman's sign, used in exact.py);
  - "# OLD MIEV0 Test Case 1 m = complex(1.5, 0.0) x = 10 s1 = 4.322e00 + 4.868e00 * 1j G = abs(2 * s1 / x) ** 2
    ... qsca == pytest.approx(2.8820" and Test Case 2 "x = 100 s1 = 4.077e01 + 5.175e01 * 1j ... 2.0944".
* Radar cross-section from the amplitude functions: sigma = 4 pi |S|^2 / k^2 (S2 in the plane holding the incident E,
  S1 across it); back-scatter sigma = (pi a^2) |sum (2n+1)(-1)^n (a_n - b_n)|^2 / x^2.

## 6. Far field (Stratton-Chu / equivalence) and its check

* Equivalent currents on a closed surface J = n x H, M = -n x E; far field r E_theta = (i k / 4 pi)(L_phi + eta0
  N_theta), r E_phi = -(i k / 4 pi)(L_theta - eta0 N_phi) with N, L the surface integrals of J, M times
  exp(-i k r_hat . r') (Balanis' radiation-vector form with j -> -i for exp(-i omega t)).
* Checked against the exact field of an oscillating dipole, Wikipedia "Dipole" (https://en.wikipedia.org/wiki/Dipole):
  "E=1/(4πε0)[ω²/(c²r)(r̂×p)×r̂+(1/r³−iω/(cr²))(3r̂[r̂⋅p]−p)]e^{iω(r/c−t)}" and
  "B=ω²/(4πε0c³)(r̂×p)(1−c/(iωr))e^{iω(r/c−t)}/r": on the Huygens sphere of a solve mesh the transform returns
  |r E_theta| = k^2 sin(theta) (the exact far field) to 4 digits at 10-150 deg and E_phi = 0 (_scratch check
  2026-12-13, reproduced in tests/bench_fullwave.py F0).

## 7. Formulations, element-size rule and findings (2026-12-13)

* Elements: Nedelec first kind degree 2 in both solvers, on 10-node tetrahedra with straight mid-edge nodes (linear
  geometry for both); nodal fields are P2 L2-projections (FEniCSx: own projection; Elmer: VectorHelmholtzCalcFields).
  A P1 projection put |S21| of a matched guide 1-3 % above 1; the P2 one 0.1 %.
* Element size: h = lambda / epw in every region (lambda in that material at the highest frequency), default 8, port
  faces and the Huygens sphere h / 2, curved faces >= 32 elements per circle (16 put a cylinder's TM010 1.1 % and a
  sphere's TM mode 1.7 % high; the geometry is flat-faceted in both solvers), no element below lambda / (16 epw);
  open studies: next to the bodies h <= D / 5 (D the largest side of the bodies' bounding box), growing to the
  wavelength rule over two elements (without it a ka = 1 sphere had air elements larger than its radius and the RCS was
  15-40 % off).
* Plane waves: scattered-field formulation (conductors hold -Einc, dielectrics carry k0^2 (eps - 1) Einc, the
  absorbing sphere is homogeneous); a total-field formulation left |r Es| = 1.15 V of spurious backscatter in an empty
  air sphere at 5 elements per wavelength (12 % of a ka = 1 conductor's), the scattered-field one 0.
* Linear algebra: FEniCSx - SuperLU in symmetric mode (the system is complex symmetric): 2.9 s instead of 46.6 s on
  10,828 unknowns; Elmer - UMFPack (BiCGStab(l) + ILU took 225 iterations / 47 s where UMFPack needed 3 s).

## 8. Elmer's iterative solver for the vector Helmholtz equation (2026-12-14)

**Source:** ElmerCSC/elmerfem, test case `fem/tests/VectorHelmholtzWaveguide/waveguide.sif` (the settings Elmer's own
regression test uses for VectorHelmholtzSolver).
**URL:** https://raw.githubusercontent.com/ElmerCSC/elmerfem/devel/fem/tests/VectorHelmholtzWaveguide/waveguide.sif
**Date read:** 2026-12-14

**Quotes** (Solver 1 lines, via the fetch tool):
> `Linear System Iterative Method = String "bicgstabl"`
> `BiCGstabl polynomial degree = Integer 4`
> `Linear System Preconditioning Damp Coefficient = Real 0.0`
> `Linear System Preconditioning Damp Coefficient im = Real -1`
> `Mass-proportional Damping = True`
> `Linear System Preconditioning = String "ILU0"`
> `Linear System Max Iterations = Integer 4000`
> `Linear System Convergence Tolerance = 1.0e-7`

**What the app takes (run_elmer_fw.py `_iter_lines`):** BiCGStab(l), degree 4, the damped (complex-shifted,
mass-proportional) preconditioner with the same coefficients, ILU1 instead of ILU0 (42 iterations; whole Elmer run 12 s
instead of 22 s with ILU0 on a 4,755-element ka = 1 sphere), 1e-9 instead of 1e-7 and 6000 iterations; a solve that does not
reach the tolerance stops the run (Abort Not Converged) - no unconverged answer is used.

**Findings (2026-12-14):** UMFPack ran out of memory ("Error occurred in umf4num: -1", UMFPACK_ERROR_out_of_memory) on
the S1 mesh of 7,556 tetrahedra / 51,908 unknowns while ~6 GB were free; on a 5,645-element S1 mesh (37,256 unknowns)
UMFPack took 308 s and the iterative solver 13 s with the same answer to 7 digits (monostatic RCS 1161.909 mm2 both)
and a peak of 0.23 GB. Open studies (absorbing sphere) use the iterative solver; closed guides / cavities keep UMFPack
(there the undamped ILU iterations were slow - section 7).
