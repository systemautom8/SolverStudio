# Response spectrum (shock) analysis - sources (close-out B12, 2026-12-13)

Every formula, constant and published value the response-spectrum study and `tests/bench_response_spectrum.py` rely on,
with a verbatim quote and the URL it was read from. PDFs were read as text with `pdftotext -layout` (the quotes keep the
PDF's words; symbols that the text layer drops are noted). Older reading of some of the same sources:
`docs/research_closeout_structural.md` section 3 (2026-12-10).

## RS 1. Participation factor, effective modal mass, cantilever values - T. Irvine

**Source**: T. Irvine, "Effective Modal Mass & Modal Participation Factors", Revision I, December 11, 2015,
https://www.vibrationdata.com/tutorials2/ModalMass.pdf

- "Let r be the influence vector which represents the displacements of the masses resulting from static application of
  a unit ground displacement. The influence vector induces a rigid body motion in all modes."
- "Define a coefficient vector L as  L = Φ^T M r  (3)"; "The modal participation factor matrix Γi for mode i is
  Γi = Li / m^ii (4)"; "The effective modal mass m eff,i for mode i is  m eff,i = Li^2 / m^ii (5)"; "Note that m^ii = 1 for
  each index if the eigenvectors have been normalized with respect to the mass matrix." (Greek letters restored; the
  text layer drops them.)
- "How many modes should be included in the analysis? Perhaps the number should be enough so that the total effective
  modal mass of the model is at least 90% of the actual mass." -> the 90 % warning (`spectrum.MASS_WARN`).
- Appendix D, "Table D-2. Bending Vibration, Fixed-Free Beam": participation factors "0.7830", "0.4339", "0.2544",
  "0.1818" (x sqrt(rho L)) and effective modal masses "0.6131 ρL", "0.1883 ρL", "0.06474 ρL", "0.03306 ρL";
  "90% of the total mass is accounted for using the first four modes."

**Exact Euler-Bernoulli values used by the benchmark (my derivation, checked against the table)**: with
beta_n L = 1.875104, 4.694091, 7.854757, 10.995541, ... (roots of cos x cosh x = -1) and
sigma_n = (sinh beta_n L - sin beta_n L) / (cosh beta_n L + cos beta_n L) (0.734096, 1.018467, 0.999224, 1.000034, ...),
the mass-normalised mode has |Y_n(L)| = 2 / sqrt(rho A L) and Gamma_n = sqrt(rho A L) 2 sigma_n / (beta_n L), so
- effective mass fraction (2 sigma_n / beta_n L)^2 = 0.61307, 0.18882, 0.06474, 0.03306 (Irvine's 0.6131, 0.1883,
  0.06474, 0.03306; 2 sigma_1 / beta_1 L = 0.78300 = Irvine's 0.7830);
- tip participation Gamma_n Y_n(L) = 4 sigma_n / (beta_n L), alternating in sign: 1.5660, -0.8679, 0.5089, -0.3638;
- frequencies f_n = beta_n^2 sqrt(EI / rho A) / (2 pi L^2).

## RS 2. Response spectrum, SRSS, CQC, three directions - E. L. Wilson

**Source**: E. L. Wilson, *Static and Dynamic Analysis of Structures*, Chapter 15 "Response Spectrum Analysis" (posted
free by the author): https://edwilson.org/bookshelf/2005/2005%20Chapter%2015%20MODIFIED%202014.pdf

- 15.3: "Where, the three Mode Participation Factors are defined by pni = - φn^T Mi in which i is equal to x, y or z."
  "For input in one direction only, Equation (15.1) is written as: ÿ(t)n + 2ζn ωn ẏ(t)n + ωn^2 y(t)n = pni ü(t)g"
  "A plot of ω y(ω)MAX is defined as the pseudo-velocity spectrum and a plot of ω^2 y(ω)MAX is defined as the
  pseudo-acceleration spectrum." -> peak modal coordinate q_n = Gamma_n Sa(f_n) / w_n^2.
- 15.6: "Another very common approach is to use the Square Root of the Sum of the Squares, SRSS, on the maximum modal
  values to estimate the values of displacement or forces. The SRSS method assumes that all of the maximum modal values
  are statistically independent."
- Eq. 15.9 "F = sqrt( Σn Σm fn ρnm fm )", "where fn is the modal force associated with mode n. The double summation is
  conducted over all modes. Similar equations can be applied to node displacements, relative displacements and base
  shears and overturning moments."
- Eq. 15.10 "ρnm = 8ζ^2 (1 + r) r^(3/2) / [ (1 - r^2)^2 + 4ζ^2 r (1 + r)^2 ]", "where r = ωn / ωm and must be equal to
  or less than 1.0. It is important to note that the cross-modal coefficient array is symmetric and all terms are
  positive." (the equation is typeset; transcription checked against the text layer "8 2 (1 + r)r 3/ 2" /
  "(1 - r 2 )2 + 4 2r(1 + r)2".) Wilson's reference [1] is "A Replacement for the SRSS Method in Seismic Analysis"
  (Wilson, Der Kiureghian, Bayo 1981).
- Table 15.1 "Modal Cross-Correlation Coefficients - ζ = 0.05", ωn = 13.87, 13.93, 43.99, 44.19, 54.42 rad/sec:
  row 1 "1.000 0.998 0.006 0.006 0.004", row 3 "0.006 0.006 1.000 0.998 0.180", row 4 "0.006 0.006 0.998 1.000 0.186",
  row 5 "0.004 0.004 0.180 0.186 1.000" (benchmark R0; eq. 15.10 gives rho_35 = 0.1794 from the printed, rounded ω).
- 15.9.1, eq. 15.17, equal spectra in the directions: "FMAX = sqrt( F0^2 + F90^2 + Fz^2 )" "This indicates that it is
  possible to conduct only one analysis with any reference system ... This method is acceptable by most building
  codes." and 15.9.2 "For a = 1, the CQC3 method reduces to the SRSS method." -> X, Y and Z combined by SRSS.

## RS 3. Published benchmark: Ansys VM70 "Seismic Response of a Beam Structure" (Biggs)

**Source**: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM70.html and its listing
https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM70TXT.html (public help pages; read
2026-12-13).

- "Reference: J. M. Biggs, Introduction to Structural Dynamics , McGraw-Hill Book Co., Inc., New York, NY, 1964, pg.
  262, article 6.4."
- "A simply supported beam of length , mass per unit length m, and section properties shown below is subjected to a
  vertical motion of both supports. The motion is defined in terms of a seismic displacement response spectrum.
  Determine the fundamental displacement δ, and the corresponding maximum bending stress σ max ."
- "E = 30 x 10 6 psi m = 0.2 lb-sec 2 /in 2" ; "Response Spectrum Frequency, Hz Displacement, in 0.1 0.44 10.0 0.44" ;
  "I = (1000/3) in 4 A = 273.9726 in 2 = 240 in h = 14 in" (the length symbol is an image; 240 in).
- "Results Comparison Target Mechanical APDL Ratio f, H z 6.0979 6.09594 1.000 Deflection, in 0.56000 0.56016 1.000
  Stress max , psi 20158. 20399.01587 1.012"
- Listing: "MODOPT,LANB,3", "SVTYP,3 ! SEISMIC DISPLACEMENT SPECTRUM", "FREQ,.1,10", "SV,,.44,.44",
  "*GET,MCOEF,MODE,1,MCOEF ! GET MODE COEFFICIENT FOR FIRST FREQUENCY", "SET,1,1,MCOEF ! SCALE VALUES OF FIRST LOAD STEP"
  -> the target is mode 1 alone (benchmark R3 uses rs_modes = 1).
- Also: Abaqus Benchmarks 1.4.8 (same problem): "Biggs (1964) calculates the exact natural frequency of the first mode
  as 6.1 Hz, with a modal participation factor of 1.27324." and "The mass density of the beam is 1.0473 × 10^5 kg/m^3
  (0.0098 lb-s^2/in^4)" with "rectangular cross-section of width 37 mm (1.458 in) and depth 355.6 mm (14 in)"
  (https://ceae-server.colorado.edu/v2016/books/bmk/ch01s04ach44.html, quoted in research_closeout_structural.md 3.2).
  The 3-D model of R3 uses exactly this rectangle (b = 12 I / h^3 = 1.457726 in) and density m / (b h).
- Check (my calc): Gamma_1 phi_1(mid) = 4/pi = 1.27324; deflection 1.27324 x 0.44 = 0.56023 in; acceleration spectrum
  Sa = (2 pi f)^2 Sd is a straight line of slope 2 on log-log axes, so the two-point acceleration table reproduces the
  flat 0.44 in displacement spectrum exactly between 0.1 and 10 Hz.

## RS 4. CalculiX's own participation factors (used as its independent values)

**Source**: "CalculiX CrunchiX USER'S MANUAL version 2.24", G. Dhondt, http://www.dhondt.de/ccx_2.24.pdf, section 6.9.2
"Frequency analysis" (pp. 294-295).

- "All output of the eigenmodes is normalized by means of the mass matrix, i.e. the generalized mass is one."
- "Apart from the eigenfrequencies the total effective mass and total effective modal mass for all rigid body modes
  are also calculated and stored in the .dat-file. There are six rigid body modes, three translations and three
  rotations. Let us call any of these {R}. It is a vector corresponding to a unit rigid body mode, e.g. a unit
  translation in the global x-direction. The participation factors Pi are calculated by  Pi = {Ui}^T [M]{R}. (522)"
- "The effective modal mass is defined by Pi^2, the total effective modal mass by Σi Pi^2 (523)" ... "The total
  effective mass is the size of the rigid motion, i.e. it is the internal product of the rigid motion with itself:
  {R}^T [M]{R}. (524)"
- "If one would calculate infinitely many modes the total effective modal mass should be equal to the total effective
  mass. Since only a finite number of modes are calculated the total effective modal mass will be less."
  -> `run_calculix.spectrum_run` reads the X, Y, Z columns of CalculiX's PARTICIPATION FACTORS and EFFECTIVE MODAL MASS
  tables and its TOTAL EFFECTIVE MASS, and its RF of every mode at the fixture nodes.

## RS 5. Commercial conventions: interpolation, missing mass, equivalent stress (Ansys)

**Ansys MAPDL Theory Reference 15.7 "Spectrum Analysis"**:
https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_thry/thy_anproc7.html
- 15.7.5: "When , , , or are needed between input frequencies, log-log interpolation is done in the space as defined."
  (the symbols are images) -> log-log interpolation of the Sa table.
- 15.7.5: "The participation factors for the given excitation direction are defined as: (15-171) (15-172) where: =
  participation factor for the i th mode = eigenvector normalized using Equation 15-56"
- 15.7.7: "The effective mass (output as EFFECTIVE MASS) for the i th mode (which is a function of excitation
  direction) is (Clough and Penzien( [81] )): (15-199) Note from Equation 15-56 that (15-200) so that the effective mass
  reduces to ." (= Gamma_i^2 for mass-normalised modes.)
- 15.7.16: "... the modal responses of the higher modes are neglected; therefore, part of the mass of the structure is
  missing in the dynamic analysis. The missing-mass response method ( [371] and [421] ) permits inclusion of the missing
  mass effect ..." ; "= spectrum acceleration at zero period (also called the ZPA value)" ; "Because the missing-mass
  response is a pseudo-static response, it is in phase with the imposed acceleration but out of phase with the modal
  responses; therefore, the missing-mass response and the modal responses defined in Equation 15-186 are combined
  using the square root of sum of the squares (SRSS) method."
- 15.7.15: "Finally, the response of the structure is obtained by combining the responses to each spectrum using the
  SRSS method." (multi-point; agrees with RS 2 for the three directions.)

**Ansys Mechanical User's Guide 5.6.7 "Response Spectrum Analysis"**:
https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_response_spectrum_analysis_type.html
- "If strain/stress are requested, applicable results are normal strain and stress, shear strain and stress, and
  equivalent stress. Equivalent stress is a derived stress calculated using component stresses."
  -> the convention used here: every stress COMPONENT is combined over the modes (SRSS / CQC), then the von Mises
  stress of those combined components is shown. (COMSOL documents the alternative of summing a quantity's own modal
  values - "stress components are computed using the modal stresses",
  https://doc.comsol.com/6.3/doc/com.comsol.help.sme/sme_ug_theory.06.056.html - so codes differ here; the combined
  components are positive peaks that need not occur together, so this von Mises value is an estimate, as every
  combined value is.)
- Missing mass: "Missing Mass Effect is only applicable to RS Acceleration excitation." (the study's spectrum is an
  acceleration spectrum).

## RS 6. Not sourced (my choices, said where they show)

- **Outside the table**: no source read states what a code does with a mode whose frequency lies outside the spectrum
  table (Ansys 15.7.5, Abaqus 2.5.6 and COMSOL describe interpolation between points only). SolverStudio holds the end
  values and lists such modes in the results ("outside the spectrum's frequencies"); the automatic mode rule takes the
  modes up to the table's last frequency, so this only happens with a fixed mode count.
- **Mass captured** is given as a share of the part's actual mass (density x volume of the mesh) for every solver,
  following Irvine's "at least 90% of the actual mass". CalculiX's printed TOTAL EFFECTIVE MASS (eq. 524) was 99.8 %
  of the part on the fixed cantilever (R2) but 93.4 % on the VM70 half beam (R3: three faces each held in one
  direction) while its participation factor equalled the other solvers' to 5 digits - observed, not explained by the
  manual (it reads as {R}^T [M] {R} on the free dofs); so it is not used as the denominator.
- **ZPA** = the table's value at its last frequency (the high-frequency end of an acceleration spectrum is the rigid
  response; Ansys reads it from the user as ZPA on MMASS).
- **Base reaction** = the force the part's elastic structure passes into the held dofs (sum of K u over them; for
  CalculiX its RF) - per mode, combined like every other result. It differs from the inertia form Gamma^2 Sa by the
  inertia of the mass on the held nodes themselves (vanishes with mesh refinement; R2 shows the size).
- **Two close modes, R1** (hand calculation, 2-DOF): masses 1 t, ground springs 100 and 104 N/mm, coupling 2 N/mm:
  K = [[102, -2], [-2, 106]], lambda = (208 -/+ sqrt(4^2 + 4 x 2^2)) / 2 = 101.17, 106.83 (rad/s)^2, phi from
  (K - lambda I) phi = 0, Gamma = phi^T 1, u_i = phi_i Gamma_i Sa / lambda_i, CQC sqrt(u1^2 + u2^2 + 2 rho u1 u2).
- **Shear / rotary-inertia estimate** in R2's print-out: Timoshenko's first-order frequency drop
  (beta_n r)^2 (1 + E / (k G)) / 2 with r = h / sqrt 12, k = 5/6 (textbook first-order expansion; printed only, not
  scored).
