# Two-way coupled current + heat + structure (close-out C4): sources

Pages and PDFs read 2026-12-13 with plain downloads (no user agent changes, no archives). Quotes are verbatim;
"(rendered)" marks equations whose PDF glyphs did not extract and are written out in plain symbols.

## 1. The 1-D wire with rho(T) (benchmarks W1-W3) - own derivation

No accessible textbook page was found that prints the closed form (Antoulinakis et al., J. Appl. Phys. 120, 135105
(2016), "Effects of temperature dependence of electrical and thermal conductivities on the Joule heating of a one
dimensional conductor", is the closest source; its PDF refused automated reading - dropped). The derivation:

Steady 1-D conduction with Joule heat, current density J along the wire (uniform: charge conservation in 1-D),
k constant, rho = rho0 (1 + beta theta), theta = T - T0, theta(0) = theta(L) = 0:

    k theta'' + J^2 rho0 (1 + beta theta) = 0
    theta'' + m^2 theta = -m^2 / beta,     m^2 = J^2 rho0 beta / k
    theta = A cos(m (x - L/2)) - 1/beta,  theta(0) = 0  ->  A = 1 / (beta cos(m L/2))
    theta(x) = (1/beta) [cos(m (x - L/2)) / cos(m L/2) - 1]

theta grows without bound as m L -> pi (cos(m L/2) -> 0): beyond it there is no positive (physical) solution - the
cosine branch for pi < m L < 3 pi has theta < -1/beta somewhere, i.e. a negative resistivity. Voltage:
U = J int rho dx = J rho0 int cos(m (x - L/2)) / cos(m L/2) dx = J rho0 (2/m) tan(m L/2); power I U.
Picard iteration theta_{n+1} = L^-1 (J^2 rho0 (1 + beta theta_n)) (L = -k d2/dx2 with the end conditions): the
error is multiplied by J^2 rho0 beta / (k lambda_1) = (m L / pi)^2 per iteration (lambda_1 = (pi/L)^2 the lowest
eigenvalue) - it converges exactly when m L < pi.

Fixed voltage U: U = 2 sqrt(rho0 k / beta) tan(m L/2) (substituting m) -> m L/2 = atan(U sqrt(beta / (rho0 k)) / 2) <
pi/2: a steady state always exists. The benchmark also solves the integral form J int_0^L rho(T(x; J)) dx = U by
adaptive quadrature + root finding and requires agreement to 1e-9 (W3).

## 2. Published sources

### 2.1 Kohlrausch's relation (benchmark K1) - Falcon, Castaing & Creyssels, arXiv cond-mat/0311453
URL: https://arxiv.org/pdf/cond-mat/0311453

> "The maximum temperature Tm is located at the contact, and is linked to the voltage-drop U by the Kohlrausch's
> equation [6,40,41] U² = 8 ∫_{T0}^{Tm} λρel dT, (3) where, ρel is the electrical resistivity and λ the thermal
> conductivity, both being dependent on the temperature T."

> "This relationship shows that the maximum temperature Tm reached at the contact is independent of the contact
> geometry…"

Use (K1): k = k0 (1 + g th), rho = rho0 (1 + b th) -> int_0^th k rho = k0 rho0 [th + (b + g) th^2/2 + b g th^3/3] =
U^2/8 at the hottest point of ANY shape whose two electrodes are equipotential and at T0, every other face insulated
electrically and thermally. The pointwise form int_{T0}^{T} k rho dT = (phi - phi1)(phi2 - phi)/2 (the same
derivation: T is a function of phi alone) is checked at every node.

### 2.2 Adiabatic wire heated by a current (benchmark W4) - Guillet & Delamarre, arXiv 1503.01279
URL: https://arxiv.org/pdf/1503.01279

> "For copper, between 77 and 1356K, the resistivity varies linearly with temperature and is classically written as
> (11) ρ(T) = ρ293K[1+α(T − 293)]"

> "However, if the temperature variation of Cp is neglected (β=0 in eq. (10)) … If J is constant during the
> electrical pulse, (33) can be expressed as (34)" (rendered:)  T = 293 + (1/α) [exp(α ρ293K J² t / (D Cp)) − 1]

Table I: > "ρ293K (10⁻⁸ Ω.m) 1.724 | α (K⁻¹) 0.00393 | Cp(293K) (J/kg/K) 393 | D (kg/m³) 8920 | Tm (K) 1356"
and > "J=10⁹ A/m²". The benchmark uses exactly these numbers (T0 = 20 C in place of 293 K).

### 2.3 Copper constants - NBS Handbook 100, Copper Wire Tables (NIST)
URL: https://nvlpubs.nist.gov/nistpubs/Legacy/hb/nbshandbook100.pdf

> "(1) At a temperature of 20 °C the volume resistivity of standard annealed copper is 1/58=0.017241 . . . ohm
> square millimetre per metre"

> "the coefficient of variation of the resistance with temperature of standard annealed copper … is: 0.00393 =
> 1/254.45 . . . per degree Centigrade."

> "The International Electrotechnical Commission specified the temperature coefficient of standard copper to be
> 0.00393 at 20 °C … based upon measurements made at the NBS by Dellinger in the intervals 10 to 100 °C. Over this
> temperature interval the temperature-resistance curve was found to be linear."

Hence the benchmark wire's sigma = 5.8e7 S/m, beta 0.0039 /K (W1-W3, K1) and the panel's tooltip value 0.00393 /K.

### 2.4 Published electro-thermal benchmark with numbers (P1) - ANSYS VM119 (Rohsenow & Choi example 6.5)
URL: https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_vm/Hlp_V_VM119.html (same data as VM173)

> "k = 13 Btu/hr-ft °F | h = 5 Btu/hr-ft2-°F | R = 0.0001 Ω/ft | ro = 0.375 in … Ta = 70°F | I = 1000 A"

Targets: > "Centerline Temperature, °F | 419.9", > "Ts, °F | 417.9", > "q, Btu/hr | 341.5".
Conversions used: 1 Btu/(hr ft °F) = 1.730735 W/(m K); 1 Btu/(hr ft² °F) = 5.678263 W/(m² K) (exact definitions of
the international table Btu, foot and hour). Resistivity = R x pi r0^2. Constant resistivity (the published case):
it checks the current -> Joule heat -> convection chain of both two-way solvers against published numbers.

### 2.5 Elmer keywords (Elmer Models Manual and ElmerSolver Manual, "January 20, 2026 … Elmer software version 26.1")
URLs: https://www.nic.funet.fi/pub/sci/physics/elmer/doc/ElmerModelsManual.pdf,
https://www.nic.funet.fi/pub/sci/physics/elmer/doc/ElmerSolverManual.pdf, sources
https://github.com/ElmerCSC/elmerfem (fem/src/modules/StatCurrentSolve.F90, HeatSolve.F90, StressSolve.F90, Stress.F90)

* StatCurrentSolve (Models Manual 17.5): `Equation String Stat Current Solver`, `Variable String Potential`,
  `Procedure File "StatCurrentSolve" "StatCurrentSolver"`, `Calculate Joule Heating Logical [True]`; material
  `Electric Conductivity Real`; boundary: > "Current Density BC Logical — Must be set to True if Neumann BC is
  used." > "Current Density Real — Neumann boundary condition for the current."
* Body force: > "Joule Heat Logical — If this flag is active, the heat equation solver will automatically compute the
  quantity [σ∇φ·∇φ] as heat source. Then it is assumed that [φ] is named Potential."
* Temperature-dependent parameters (Solver Manual ch. 2): > "Density = Variable Temperature / Real / 0 900 / 273
  1000 / 300 1020 / 400 1000 / End … Elmer then uses linear interpolation … If the value of the independent variable
  is outside the data set, the first or the last interpolating function … is used to extrapolate". (A MATC
  expression `"... tx ..."` gave identical numbers but made the heat assembly ~20x slower here - tables every 0.5 K
  are used, interpolation error ~1e-7 relative.)
* Coupled iteration (Solver Manual ch. 5): > "Steady State Max Iterations Integer — The maximum number of coupled
  system iterations." > "Nonlinear System Relaxation Factor Real … ui = λui + (1 − λ)ui−1 … The default value for the
  relaxation factor is unity." `Steady State Convergence Tolerance Real`.
* StressSolve (Models Manual ch. 6): > "τij = Cijkl εkl − βij(T − T0), (6.2) … In Elmer thermal stresses may be
  considered by giving the heat expansion tensor β and reference temperature T0 of the stress-free state." The
  source multiplies the nodal heat expansion coefficient by (T - Tref) (Stress.F90: `LoadAtIp(i) = LoadAtIp(i) +
  G(i,j) * HeatExpansion(j,j) * Temperature`, `LocalTemperature = LocalTemperature - ReferenceTemperature`): a SECANT
  coefficient. The study's alpha(T) is the instantaneous one, so mp_elmer gives Elmer eps_th(T) / (T - T_ref).
  > "Displace Mesh Logical — Should the mesh be deformed by the displacement field."
* Note: on the devel branch StressSolve now forwards to ElasticSolve; the 26.1 Windows build used here is the
  release (its results checked by C1-C3).

## 3. Candidates tried and dropped

* ANSYS VM223 "Electro-Thermal Microactuator Analysis" (Mankame & Ananthasuresh 2001): resistivity constant
  (`MP,RSVX,1,4.2E-4`), needs surface radiation (`SF,ALL,RDSF,0.7,1`) and 8 temperature-dependent convection tables,
  large deflection (`NLGEOM,ON`), target 27 um read off a figure of the paper. Radiation and h(T) are not in the
  coupled study - not reproducible as specified.
* Elmer test ThermalActuator (sigma(T) table, heat, stress): its reference is a solver norm of that mesh
  (`Reference Norm = Real 6.143556E-07`), not a physical value - no number to compare.
* COMSOL thermal actuator: constant conductivity and no numeric results in the document.
* Abaqus Verification 1.3.38 (coupled thermal-electrical conductor): its closed form is an image that did not extract.

## 4. Thermoelastic law with temperature-dependent moduli

Both solvers use the total (secant) form sigma = C(E(T), nu) : (eps - eps_th(T) I), eps_th(T) = int_{Tref}^{T}
alpha(s) ds (Elmer's eq. 6.2 above with the secant coefficient; scikit-fem the same at every integration point). It
is path independent (an elastic law). For a bar held axially, sigma_zz = -E(T) eps_th(T). The incremental
(hypoelastic) rate form d sigma = E(T) (d eps - alpha dT) integrates to -int E alpha dT for the same bar; it differs
when E changes with T (C1 prints both: 655.2 vs 690.7 MPa for the table used) and depends on the heating path - it is
not what Elmer (or ANSYS / Abaqus elastic materials) implement, so it is not used.
