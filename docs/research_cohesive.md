# Delamination and adhesive joints with cohesive zones (research, source-checked)

Compiled 2026-12-25 for item F8 of docs/PLAN_2026-12-24.md ("Delamination and adhesives"): traction-separation laws, the numbers that decide whether a run is right, what the solvers on Windows really contain, benchmarks with full data, and the pass limits fixed before any run.

**Rules used in this file** (same as docs/research_closeout_structural.md)
- Every number was read from the source URL next to it, opened on 2026-12-24 or 2026-12-25 (text of PDFs with pdftotext / PyMuPDF; tables and equations that extract badly were checked on the page image).
- Text in "double quotes" is quoted as the source prints it.
- Curve points marked **(plot)** come from the vector graphics of the PDF. Where the report also prints the value, the extracted point agrees within 0.2 % (for example 1525.4 N against the printed 1526 N). Points marked **(by eye)** were read from a picture and carry about 2 to 3 %.
- Values I computed are marked **(my calc)** with the formula or the method (Appendix B). They are consistency checks and the reason for a limit, never the target, unless the section says so.
- Anything that could not be confirmed from an opened source is marked **NOT CONFIRMED**.
- Only public pages and free documents were used. No web archives, no paywalled or licensed documents. Sources that could not be read are in Appendix A.
- Units: N, mm, MPa, N/mm (1 kJ/m² = 1 N/mm) unless stated.

**Short names of the NASA reports used below**

| Short name | URL |
|---|---|
| TM-2002-211737 (Camanho, Dávila) | https://ntrs.nasa.gov/api/citations/20020053651/downloads/20020053651.pdf |
| TM-2005-213547 (Turon, Dávila, Camanho, Costa) | https://ntrs.nasa.gov/api/citations/20050160472/downloads/20050160472.pdf |
| TM-2008-215123 (Krueger) | https://ntrs.nasa.gov/api/citations/20080015439/downloads/20080015439.pdf |
| CR-2011-217305 (Krueger) | https://ntrs.nasa.gov/api/citations/20110023248/downloads/20110023248.pdf |
| CR-2012-217562 (Krueger) | https://ntrs.nasa.gov/api/citations/20120007197/downloads/20120007197.pdf |
| CR-2012-217588 (Krueger) | https://ntrs.nasa.gov/api/citations/20120012955/downloads/20120012955.pdf |
| Song et al. 2008 | https://ntrs.nasa.gov/api/citations/20080020385/downloads/20080020385.pdf |

The recommendation, the benchmark list with limits, the inputs, the refusals and the open questions are in sections 6 to 10.

---

## 0. Short answer

1. **Two independent solvers are possible today**: an own static solver with zero-thickness interface elements (scikit-fem or FEniCSx assembly) and OpenRadioss / OpenCourant with `/MAT/LAW117` in explicit dynamics. Code_Aster has the matching law (`CZM_TURON`) and a current Windows package; it becomes the static partner once plan item S1 is done.
2. **CalculiX 2.24 has no cohesive zone at all**, neither elements nor contact damage. Elmer has none. The Kratos wheels installed today have none.
3. **The growth load is a safe target, the peak load is not.** While the crack grows, the load at a given displacement depends on the toughness and hardly on the assumed strength. The peak falls with the strength: 1 to 4 % in the composite DCB cases, 3 to 21 % in an ENF, 30 % in the weakest case of section 5.3 (section 2.7). Limits therefore sit on the growth branch. Peaks are judged only where a finite-strength reference exists.
4. **Two solvers with the same law cannot reveal a wrong law.** The mixed-mode cases (MMB, SLB) against fracture-mechanics references can. One published law option was about 35 % too high there (section 1.6).
5. **At least 3 elements must lie in the cohesive zone, 5 are better.** The zone is often about 1 mm long in carbon/epoxy (0.3 to 4 mm in the sets below), so the elements are typically 0.2 to 0.3 mm long. A 1 mm mesh gave +18 % on the peak, a 2 mm mesh +45 % (section 2.2).

---

## 1. The law and what it needs

### 1.1 Bilinear law, one mode

Source: NASA/TM-2002-211737 (Camanho, Dávila, 2002), https://ntrs.nasa.gov/api/citations/20020053651/downloads/20020053651.pdf

- Traction rises with the penalty stiffness K to the strength τ, then falls linearly to zero. Onset opening δ0 = τ/K, final opening δf = 2·Gc/τ, area under the curve = Gc.
- Damage from the largest opening so far, eq. (44): d = δf·(δmax − δ0) / [δmax·(δf − δ0)], traction = (1 − d)·K·δ. δmax never decreases, so unloading goes back to the origin.
- In compression the full normal stiffness stays, eq. (43): the faces must not pass through each other.

### 1.2 Mixed mode

δn = opening, δs = resulting sliding, <x> = max(x, 0), β = δs/δn, δm = sqrt(<δn>² + δs²). Same report:

| Step | Formula | Eq. |
|---|---|---|
| Onset, quadratic nominal stress | (<tn>/τn)² + (ts/τs)² = 1 | (27) |
| Onset opening | δ0 = δn0·δs0·sqrt[(1 + β²)/(δs0² + β²·δn0²)] for δn > 0, else δs0 | (33) |
| Growth, power law | (GI/GIc)^α + (GII/GIIc)^α = 1 | (34) |
| Growth, Benzeggagh-Kenane (B-K) | Gc = GIc + (GIIc − GIc)·(GII/GT)^η, GT = GI + GII | (35) |
| Final opening, B-K | δf = 2/(K·δ0)·[GIc + (GIIc − GIc)·(β²/(1 + β²))^η] | (40) |
| Final opening, power law | δf = 2(1 + β²)/(K·δ0)·[(1/GIc)^α + (β²/GIIc)^α]^(−1/α) | (41) |

- With mode III, GII is replaced by Gshear = GII + GIII.
- Choice of the criterion: "the power law criterion obtained from (34) with α = 1 was found to be suited to predict failure of thermoplastic PEEK matrix composites"; but it "failed to accurately capture the dependence of the mixed-mode fracture toughness on the mode ratio occurring in epoxy composites using both α = 1 and α = 2". So B-K is the default for epoxy.
- Mode III: "there is no reliable mixed-mode delamination failure criterion incorporating Mode III because there is no mixed-mode test method available incorporating Mode III loading".
- Integration: "Newton-Cotes full integration is used in the decohesion element proposed here."

### 1.3 Exponential law (Xu-Needleman)

Ansys Theory Reference 4.11, https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/ans_thry/thy_mat11.html (equation images): Tn = e·σmax·Δn·exp(−Δn)·exp(−Δt²) with Δ = opening / characteristic opening; energy φn = e·σmax·δ̄n (4-282), φt = sqrt(e/2)·τmax·δ̄t (4-283). Needed only to read the Ansys case in section 5.11. The same page says its bilinear law is "based on the model proposed by Alfano and Crisfield".

### 1.4 Inputs and where they come from

| Input | Test or source | Effect |
|---|---|---|
| GIc | DCB | growth load and peak in opening |
| GIIc | ENF | growth load and peak in sliding |
| η or α | MMB at 20, 50, 80 % mode II | mixed-mode growth |
| τn, τs | short-beam / flatwise tension, or bulk adhesive | peak only; size of the zone |
| K | computed, not measured (section 2.1) | none if chosen right |
| Adhesive: E, G, thickness t | data sheet | K = E/t and G/t |

Scatter of measured toughness is large. Reeder (NASA), https://ntrs.nasa.gov/api/citations/20040085979/downloads/20040085979.pdf, on a round robin: "some labs reported toughness values that were less than 50% of the results from other labs performing the same tests on specimens from the same batch of material".

### 1.5 Published data sets

**Laminates** (GPa, N/mm, MPa). E22 = E33, G12 = G13, ν12 = ν13.

| Set | E11 / E22 | G12 / G23 | ν12 / ν23 | GIc | GIIc | τn | τs | B-K η | Source |
|---|---|---|---|---|---|---|---|---|---|
| T300/977-2 | 150.0 / 11.0 | 6.0 / 3.7 | 0.25 / 0.45 | 0.352 | - | 60 | - | - | TM-2005-213547 Table 5 |
| AS4/PEEK (APC2) | 122.7 / 10.1 | 5.5 / 3.7 | 0.25 / 0.45 | 0.969 | 1.719 | 80 | 100 | 2.284 | TM-2002-211737 |
| AS4/3501-6 | 148 / 10.50 | 5.61 / 3.17 | 0.27 / not printed | 0.08 | 0.55 | 53.78 | 86.88 | 1.8 | Song, Dávila, Rose 2008 |
| IM7/8552 | 161 / 11.38 | 5.2 / 3.9 | 0.32 / 0.45 | 0.212 | 0.774 | not printed | not printed | 2.1 | CR-2012-217562, CR-2012-217588 Table II |
| T800/924 | 126 / 7.5 | 4.981 / 3.321 | 0.263 / 0.263 | 0.281 | - | not printed | - | - | CR-2012-217588 Table I |
| T300/1076 | 139.4 / 10.16 | 4.6 / 3.54 | 0.30 / 0.436 | 0.1703 | 0.494 | not printed | not printed | 1.62 | TM-2008-215123, CR-2012-217588 Table I |
| C12K/R6376 | 146.9 / 10.6 | 5.45 / 3.99 | 0.33 / 0.33 | 0.3405 | 1.2859 | not printed | not printed | 3.39 | CR-2012-217588 Table III and Fig. 5 |

- **Two values for one specimen.** The 2002 report prints 0.268 N/mm and 45 MPa for T300/977-2, the 2005 report 0.352 N/mm and 60 MPa. Beam theory gives 55.1 N with 0.268 and 63.1 N with 0.352 (my calc); the test gave 62.52 N. Use the 2005 set.
- CR-2011-217305 uses 0.21 / 0.78 / 2.57 for IM7/8552. The later reports use 0.212 / 0.774 / 2.1. The ENF load differs by 0.4 % (my calc).

**Adhesives**

| Adhesive | E / G GPa | GIc / GIIc | τn / τs | Mixed-mode law | Source |
|---|---|---|---|---|---|
| Araldite AV138 (brittle) | 4.89 / 1.56 | 0.2 / 0.38 | 39.45 / 30.2 | quadratic onset, power law, **exponent not printed** | https://doi.org/10.3390/polym16070964 |
| Araldite 2015 (ductile) | 1.85 / 0.56 | 0.43 / 4.7 | 21.63 / 17.9 | same | same |
| LORD 320/322 | "1586 MPa" in all directions | 0.3 / 1.2 | 30.6 / 30.6 | quadratic onset, B-K, **exponent not printed** | https://pmc.ncbi.nlm.nih.gov/articles/PMC9694882/ |
| FM-300M, 0.254 mm | two superposed bilinear laws, see below | 1.25 / 7.9 | see below | - | https://ntrs.nasa.gov/api/citations/20140004578/downloads/20140004578.pdf |

FM-300M, law pairs (K in N/mm³, strength in MPa, energy in N/mm): opening 11 500 / 88 / 1 plus 1 000 / 1.24 / 0.25; sliding 4 000 / 45 / 4 plus 180 / 21 / 3.9. It shows what a tough film adhesive needs: one bilinear law is not enough when the shape of the softening matters.

### 1.6 The weak spot: the mode mix changes while a point opens

Song, Dávila, Rose, "Guidelines and Parameter Selection for the Simulation of Progressive Delamination", 2008, https://ntrs.nasa.gov/api/citations/20080020385/downloads/20080020385.pdf, on an MMB specimen:

- With Abaqus' standard B-K option, where Gc "is determined in terms of the accumulated energy release rates", the responses "overpredict the force required for crack propagation by approximately 35%".
- With a table of Gc against the current mode ratio "the predicted results correlate well with the analytical solution and with the VCCT prediction".
- "indicates that the mode-mixity changes during damage evolution."
- Strengths matter too: the three strength pairs "differ by approximately 6%"; the user element was good only when both strengths were adjusted (24.2 and 63.7 MPa).

What follows for this program:

1. Take the mode ratio from the **current openings** (as TM-2002-211737, LAW117 and CZM_TURON do), not from accumulated energies.
2. **Match the strengths to the toughnesses.** The same damage value should mean the same spent share of the toughness in both modes. That needs equal δ0/δf in both modes, hence Ks/Kn = (GIc/GIIc)·(τs/τn)²; with one stiffness for both, τs = τn·sqrt(GIIc/GIc) (my derivation). NASA's working pair fulfils it: 63.7/24.2 = 2.63 against sqrt(0.55/0.08) = 2.62.
   - Needed Ks/Kn (my calc): AS4/PEEK 0.881, AS4/3501-6 0.380, AV138 0.308, Araldite 2015 0.063.
   - LAW117 and own code accept two stiffnesses. CZM_TURON has one, so there only the strengths can be matched.
   - Turon's papers on a mode-dependent penalty stiffness are closed; that they print the same formula is **NOT CONFIRMED**.
3. Error that remains with matched strengths (my calc, beam model of Appendix B4, load on the growth branch at equal displacement). It is part of the mixed-mode limits in section 7:
   - three MMB cases: −1.9 to +2.3 % against the mean of two published codes;
   - SLB case: +1.0 to +4.6 % against the published curve, but **+6 to +8 % against beam theory**, which itself lies 3.4 to 4.6 % below that curve. The law alone is therefore worth about 7 %.

---

## 2. Numbers that decide whether a run is right

### 2.1 Penalty stiffness

Source: NASA/TM-2005-213547 (Turon, Dávila, Camanho, Costa), https://ntrs.nasa.gov/api/citations/20050160472/downloads/20050160472.pdf

- K = α·E3/t (13), t = thickness of the thinner arm. "For values of α greater than 50, the loss of stiffness due to the presence of the interface is less than 2%".
- Table 3, E3 = 11 kN/mm², α = 50: t = 1 / 2 / 3 / 5 mm gives K = 5.5e5 / 2.75e5 / 1.83e5 / 1.1e5 N/mm³.
- Curves with K "greater than 10^4 N/mm³ are virtually identical" (2.5 mm elements); the iteration count grows above 10^10.
- Too large a value: "The optimum value for the penalty parameter is the largest value that does not lead to numerical problems." (TM-2002-211737). Abaqus: "A very large penalty stiffness is detrimental to the stable time increment in Abaqus/Explicit and may result in ill-conditioning of the element operator in Abaqus/Standard." (https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html)
- An adhesive layer has its real stiffness: K = E/t, G/t.
- **Lower bound that is easy to miss:** the law exists only if δf > δ0, that is Gc > τ²/(2K). Below it there is no softening branch. OpenRadioss then raises the toughness with only a warning (section 3.4).

### 2.2 Length of the cohesive zone and elements in it

lcz = M·E·Gc/τ² (14), E = E2 for unidirectional plies; Ne = lcz/le (15) (TM-2005-213547).

| Author, as listed there | M |
|---|---|
| Hui | 0.21 |
| Irwin | 0.31 |
| Dugdale / Barenblatt | 0.4 |
| Rice / Falk | 0.88 |
| Hillerborg | 1 |

- Elements needed, as quoted there: Moës and Belytschko "more than 10", Falk "between 2 and 5", Dávila and Camanho 3 in mode I.
- Song et al.: "a minimum of three elements in the cohesive zone is required to accurately represent the fracture energy".
- "a mesh size of le ≤ 0.5mm is necessary to obtain converged solutions. The predictions made with coarser meshes significantly overpredict the experimental results." "For a mesh size of 0.25mm, four elements would span the cohesive zone."

**Mesh study T300/977-2 DCB, Fig. 8 of TM-2005-213547** (plot), maximum load in N:

| le mm | 0.125 | 0.25 | 0.5 | 1 | 2 | 2.5 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|---|---|---|
| nominal strength | 57.0 | 57.8 | 61.1 | 67.1 | 82.4 | 106.6 | 133.1 | 196.2 | 275.9 |
| error (my calc) | 0 | +1.4 % | +7 % | +18 % | +45 % | +87 % | +134 % | +244 % | +384 % |
| lowered strength (2.3) | 57.0 | 57.9 | 57.3 | 56.8 | 57.4 | 56.5 | 64.3 | 78.2 | 91.4 |

**Zone lengths** (my calc): formula with M = 1, and the length found in the beam models of Appendix B.

| Case | Formula M = 1 | Beam model | Element for 5 in the zone |
|---|---|---|---|
| T300/977-2, 60 MPa, mode I | 1.08 | 1.25 | 0.25 |
| AS4/PEEK, 80 MPa, mode I | 1.53 | 1.26 | 0.25 |
| AS4/PEEK, 100 MPa, mode II | 1.74 | 3.95 | 0.8 |
| AS4/3501-6 I / II | 0.29 / 0.77 | - | 0.06 / 0.15 |
| IM7/8552, 30 / 57.3 MPa, MMB 20 / 50 / 80 % | - | 1.0-1.2 / 1.4 / 2.6-3.4 | 0.2 / 0.25 / 0.5 |
| AV138, adherend E2, I | 1.13 | - | 0.2 |
| Araldite 2015, adherend E2, I | 8.1 | - | 1.6 |

The formula is only an estimate (it is too short in mode II). **The program must measure the zone in the result**: length over which 0 < d < 1 at the peak and during growth.

### 2.3 Lower strength for coarse meshes

τ̄ = sqrt(M·E·Gc/(Ne·le)) and T = min(τ̄, τ) (16, 17) (TM-2005-213547). It keeps the growth load right up to 2.5 mm elements in the table above. It is wrong where the strength decides the load (short overlaps, no starter crack) and lowers the peak in sliding. Use it only for growth from an existing crack, for **both** strengths, and say so in the window.

### 2.4 Viscous regularisation

- Abaqus: damage follows with a delay, dDv/dt = (D − Dv)/μ. "Using viscous regularization with a small value of the viscosity parameter (small compared to the characteristic time increment) usually helps improve the rate of convergence of the model in the softening regime, without compromising results." (32.5.6, URL above)
- Published effect, two-crack laminate, step time 1 (by eye, https://ceae-server.colorado.edu/v2016/books/bmk/ch02s07ach166.html): first peak about 48 N without, 48-49 N with μ = 1e-4, 53 N with 5e-4, 60 N with 1e-3. "Larger values of μ, while providing better convergence, affect the results more than smaller viscosity values. The appropriate value ... is problem dependent and requires judgement on the part of the user."
- Extra energy (my calc): ΔG/Gc ≈ 2·(μ/t)·ln(δf/δ0), t = time from onset to failure of one point. For δ0/δf = 0.01 the exact integration gives 0.09 % at μ/t = 1e-4, 0.94 % at 1e-3, 11 % at 1e-2. The local peak stress rises much faster (+61 % at 1e-2).
- NASA (FM-300M paper): "all artificial damping terms were set to zero to ensure that the models dissipate the correct amount of fracture energy".
- **Rule: no viscosity.** If it is ever needed, its energy stays below 2 % of the interface energy and halving it changes the peak by less than 2 %.

### 2.5 Following the load past the peak

- Under a given displacement the ENF, MMB (50 and 80 %) and SLB specimens snap back: "the values of the critical displacements also decreased at the same time" (CR-2011-217305). A static solver with displacement control stops or jumps there.
- Börjesson, Remmers, Fagerström, Comput. Mech. 70 (2022), open access, https://research.chalmers.se/publication/530333/file/530333_Fulltext.pdf: "A displacement controlled solution scheme is not able to trace the equilibrium path (dashed part) after the force drop (snap-back)." Their control uses the dissipated energy, "based on the integrated rate of dissipation in each material point", and is "only applicable if the structure being analysed exhibit some energy dissipation". So start with displacement control, then switch.
- Code_Aster offers PILOTAGE type PRED_ELAS for CZM_TURON (section 3.3).
- Simple and sufficient for one load factor: hold the damage, solve with the secant stiffness, compute the load factor for the wanted displacement, update the damage, repeat until it stops changing. This jumps over the snap-back at constant displacement and lands on the growth branch, as a displacement-controlled test does.
- Abaqus on the difficulty: "Convergence difficulties may also occur during unstable crack propagation, when the energy available is higher than the fracture toughness of the material." (https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm42.html)

### 2.6 Slow loading in an explicit solver

- Abaqus: "As a general rule the kinetic energy of the deforming material should not exceed a small fraction (typically 5% to 10%) of its internal energy throughout most of the process." (https://ceae-server.colorado.edu/v2016/books/gsk/ch13s04.html). Density times f² gives time step times f (https://ceae-server.colorado.edu/v2016/books/gsk/ch13s03.html).
- Interface time step sqrt(ρ·he/K) (my calc, he = 0.25 mm, ρ = 1.6e-9 t/mm³): 2.0e-7 / 6.3e-8 / 2.0e-8 s for K = 1e4 / 1e5 / 1e6 N/mm³, against 2.6e-8 s for a 0.25 mm element along the fibres. K up to 1e6 costs little.
- First bending period of a free 30 mm arm, 1.5 mm thick, T800/924 (my calc): 0.42 ms; it grows with a². The loading time must be many periods of the longest arm.
- At an unstable jump the arms swing. In that window the kinetic energy rule cannot hold; loads are compared only after it.

### 2.7 What the strength does to the peak

Ratio of the cohesive peak to the fracture-mechanics peak (my calc, Appendix B2 to B4):

| Specimen | Strength MPa: ratio |
|---|---|
| DCB T300/1076 | 20: 0.964, 30: 0.974, 45: 0.982, 60: 0.986 |
| DCB T800/924 | 30: 0.967, 40: 0.974, 60: 0.982 |
| ENF IM7/8552 (beam model without root flexibility) | 40: 0.793, 60: 0.852, 90: 0.897, 120: 0.921, 300: 0.967 |
| ENF IM7/8552 (with root flexibility) | 57.3: 0.881 |
| MMB IM7/8552 20 / 50 / 80 %, 30 / 57.3 MPa | 0.967 / 0.948 / 0.928 |

The growth loads of the ENF, MMB and SLB runs change by at most 1.1 % between about 30/57 and 47/90 MPa (my calc). Published support: NASA's cohesive ENF for AS4/PEEK gives 695.94 N; beam theory times the ratio for 100 MPa gives 749.8 · 0.932 = 698.8 N (my calc).

---

## 3. What the solvers on Windows really have

| Solver | Cohesive law with mixed mode? | Usable here for |
|---|---|---|
| Own code (scikit-fem, or FEniCSx native assembly + SciPy) | to be written, all formulas in section 1 | static solver, first partner |
| OpenRadioss / OpenCourant | **yes**: `/MAT/LAW117` + `/PROP/TYPE43` | explicit solver, second partner |
| Code_Aster 18.2.1 (conda-forge, win-64) | **yes**: `CZM_TURON`, not installed yet | static, with snap-back control |
| CalculiX 2.24 | **no** | crack closure check only |
| Kratos 10.4.4 | installed wheels: **no**; PyPI wheel Poromechanics: pure modes only | not recommended |
| Elmer 26.1 | **no** | nothing |

### 3.1 CalculiX 2.24

Read: manual https://www.dhondt.de/ccx_2.24.pdf, source https://www.dhondt.de/ccx_2.24.src.tar.bz2, change list https://www.dhondt.de/new_calc.htm.

- "cohes" occurs in the manual only for the Mohr-Coulomb cohesion. None of the 1200 source files contains cohes, delamin, debond or traction-separation. **There is no `*COHESIVE BEHAVIOR` and no `*COHESIVE SECTION`.**
- `*DAMAGE INITIATION` exists, with RICE TRACEY and JOHNSON COOK, on plastic strain. An element is deleted when the limit is reached. It has no toughness.
- `*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=TIED` "simulates a truly linear relationship between the pressure and the overclosure for positive and negative pressures". It never fails.
- `*SPRING, NONLINEAR` takes a force table without memory: a softened spring would heal on unloading. No arc-length control.
- Use: forces and openings at the crack front for the crack closure check (section 4).

### 3.2 Kratos 10.4.4

- The installed Structural and Constitutive Laws wheels hold no interface element. `TractionSeparationLaw3D` there is a layered composite law.
- PyPI has a Windows wheel KratosPoromechanicsApplication 10.4.4 (https://pypi.org/project/KratosPoromechanicsApplication/) with `UPlSmallStrainInterfaceElement` (displacement plus liquid pressure, which must be fixed) and these laws (source at tag v10.4.4, https://github.com/KratosMultiphysics/Kratos/tree/v10.4.4/applications/PoromechanicsApplication/custom_constitutive/interface_element_laws):
  - `BilinearCohesive`: one strength and one critical opening for all modes.
  - `ExponentialCohesive`: two toughnesses and a B-K exponent. Its mode ratio equals the energy ratio only for equal strengths (my derivation).
  - `IsotropicDamageCohesive`: exact only in pure modes (my reading).
  - The first two use the last converged state, so the result depends on the load step (my reading).
- KratosGeoMechanicsApplication: elastic and Coulomb interface laws, or a user library.
- Verdict: possible third opinion for pure modes, not a partner for mixed mode.

### 3.3 Code_Aster 18.2.1

- **Windows package exists and is current:** conda-forge `code-aster` 18.2.1, win-64, 24.1 MB, dated 2026-12-22, Python 3.11 to 3.15 (https://anaconda.org/conda-forge/code-aster). Recipe (https://raw.githubusercontent.com/conda-forge/code-aster-feedstock/main/recipe/recipe.yaml): "Windows: sequential only (no MPI MUMPS/PETSc build for ifx)". Licence line: "GPL-3.0-only AND CECILL-C AND Apache-2.0 AND LGPL-3.0-only". The package list contains `czm_turon.py`. The packagers test five cases on Windows, none of them cohesive.
- **CZM_TURON**, R7.02.21, https://docaster-en-codeaster-doc-4113bb35b8213385c636b94f1536856d7f617.gitlab.io/manuals/man_r/r7/r7.02.21/index.html: data `RUPT_TURON` with GC_N, GC_T, SIGM_C_N, SIGM_C_T, **one** stiffness K, ETA_BK, C_RUPT (default 0.001), CRIT_INIT "YE" (quadratic) or "TURON". Joint elements, STAT_NON_LINE, PILOTAGE PRED_ELAS. Equal toughness for sliding and tearing.
- Read in the source (https://gitlab.com/codeaster/src/-/raw/main/bibfor/comport/lcejtu.F90): C_RUPT enters only the tangent of broken points, so a broken joint carries no traction; full K in compression; the tangent ignores the change of the mode ratio; the dissipated energy per area is stored.
- The other laws (CZM_EXP_REG, CZM_LIN_REG, CZM_OUV_MIX, CZM_TAC_MIX, CZM_EXP_MIX, CZM_TRA_MIX, CZM_FAT_MIX, CZM_LAB_MIX, CZM_ELAS_MIX), R7.02.11 on the same site (…/r7.02.11/index.html), have **one toughness and one strength for all modes**. Good for pure modes; the "MIX" laws need no penalty stiffness.
- Trap: R7.02.21 prints η = 2.84 for the AS4/PEEK set. NASA prints 2.284.
- Its own Turon tests (ssnv110a, d, e) compare only with CZM_LIN_REG and with stored values. So the outside check is still to be done here.
- The SourceForge project "asterwin" holds files of 2007 and is obsolete (https://sourceforge.net/projects/asterwin/).

### 3.4 OpenRadioss / OpenCourant

- https://github.com/OpenRadioss/OpenRadioss answered 404 on 2026-12-25. OpenCourant (https://github.com/OpenCourant/OpenCourant) calls itself "the community continuation of OpenRadioss". **The two share one code base and count as one solver.**
- `/MAT/LAW117`, https://help.altair.com/hwsolvers/rad/topics/solvers/rad/mat_law117_starter_r.htm: "only compatible with solid hexahedron elements (/BRICK) and the TYPE43 property (cohesive solid). This material is not compatible with any failure model." Fields: RHO, EN, ET (stiffness per thickness), Imass, Idel, Irupt (1 power law, 2 B-K), TN, TT, GIC, GIIC, EXP_G, EXP_BK, Gamma.
- Source read (OpenCourant, `engine/source/materials/mat/mat117/sigeps117.F90` and neighbours): it is the law of section 1.2 with separate EN and ET, 2 × 2 points, undamaged EN in compression, damage that never falls. The help page misprints the power law (β·ET where the source has β²·ET).

**Traps found in the source**

| Trap | Consequence | Rule for the deck |
|---|---|---|
| Idel = 1 by default: the element goes when **one** of 4 points fails | too little energy | write Idel = 4 |
| GIC < TN²/(2·EN), or the same in shear: the starter raises the toughness with a warning only | silent change of the input | check before writing, refuse |
| After deletion nothing keeps the faces apart | arms pass through each other in ENF, MMB | own contact between the faces |
| (EN + ET)·area enters the time step | small step for large K | K ≤ 1e6 N/mm³ |
| Card columns differ between deck formats 2021, 2022 and 2612 | values read into the wrong field | one format, checked in the starter listing |

- Card layout for the format the program writes (read from the starter source): RHO `%20lg`; EN, ES `%20lg` ×2, Imass, Idel, Irupt `%10d` ×3; two function ids `%10d` ×2, TN, TS, Fscale_x `%20lg` ×3; GIC, GIIC, EXP_G, EXP_BK, GAMMA `%20lg` ×5. `/PROP/TYPE43`: Ismstr `%10d`, true thickness in columns 81 to 100.
- Other connection laws: `/MAT/LAW83` with `/FAIL/SNCONNECT` and `/MAT/LAW59` with `/FAIL/CONNECT`. Whether their failure models can reproduce toughness with B-K was not checked (the help pages of LAW59 and TYPE43 answered 404). LAW116 exists as well (https://help.altair.com/hwsolvers/rad/topics/solvers/rad/mat_law116_starter_r.htm), as do LAW120 and LAW169; not examined. LAW117 is the one that carries the law of section 1.2.
- No public DCB, ENF or MMB example of Altair was found.

### 3.5 FEniCSx, scikit-fem, Elmer

- FEniCSx: two tutorials by J. Bleyer with own interface integrals between subdomains, https://bleyerj.github.io/comet-fenicsx/tours/interfaces/czm_interface_only/czm_interface_only.html and https://bleyerj.github.io/comet-fenicsx/tours/interfaces/intrinsic_czm/intrinsic_czm.html ("demonstrates how to formulate a cohesive zone model (CZM) involving two subdomains connected by a cohesive interface"). They use the PETSc solver; "PETSc and petsc4py are not available on Windows" (https://raw.githubusercontent.com/FEniCS/dolfinx/main/README.md). So native assembly plus SciPy and an own iteration are needed.
- scikit-fem: no cohesive example in https://scikit-fem.readthedocs.io/en/latest/listofexamples.html; Example 4 (two elastic bodies in contact) shows the coupling of two meshes. A zero-thickness element with doubled nodes is a small own routine.
- Elmer: the 2 237 lines of https://raw.githubusercontent.com/ElmerCSC/elmerfem/devel/fem/src/SOLVER.KEYWORDS hold no keyword for cohesion, debonding or crack.

---

## 4. Virtual crack closure as an extra check

Formulas, TM-2008-215123 (Krueger), https://ntrs.nasa.gov/api/citations/20080015439/downloads/20080015439.pdf, Fig. 4, four-node elements of length Δa, 2-D per unit width:

- GI = −F'y·(v' − v'*)/(2Δa), GII = −F'x·(u' − u'*)/(2Δa); in 3-D divided by 2Δa·b, GIII likewise. Forces at the front, openings one element behind it.
- Critical load from any elastic run: Pcrit = P·sqrt(Gc/GT) (5), with Gc at the computed mode ratio.
- Crack front between two different orthotropic layers: the modes depend on Δa. Krueger chose Δa of about three ply thicknesses in that case. Between two equal plies there is no such effect.

**Two uses in this program**

1. **Check of the elastic model before any cohesive run.** Fixed crack, one small linear job in CalculiX. Published points (first crack length of each benchmark):

| Case | Displacement mm | Load N | GT N/mm | GII/GT |
|---|---|---|---|---|
| DCB T300/1076, 2-D | δ/2 = 0.758 | 62.0 | 0.1703 | 0 |
| DCB T800/924, 2-D | δ = 1.98 | 92.335 | 0.281 | 0 |
| ENF IM7/8552 | 1.42 | 1526 (Abaqus), 1535 (Ansys) | 0.78, 0.774 | 1 |
| MMB, c = 92.9 | 1.64, 1.65 | 128.5, 128.6 | Gc(0.2) = 0.2311 (my calc) | 0.2 |
| MMB, c = 41.3 | 1.34, 1.33 | 385, 375 | Gc(0.5) = 0.3431 (my calc) | 0.5 |
| MMB, c = 27.3 | 1.65, 1.63 | 751, 729 | Gc(0.8) = 0.5637 (my calc) | 0.8 |
| SLB C12K/R6376 | 2.88 | 408 | 0.383 (my calc) | 0.40 (my calc) |

2. **Check of the result.** Take the final front of the cohesive run (boundary of fully broken points), bond the rest, apply the final displacement, compute GT/Gc(mode ratio). It must be about 1 while the crack grows. This tests the law with fracture mechanics, independent of any cohesive code. It is valid only if the zone is short against the crack: a zone of 10 % of the crack length shifts G by up to about 10 % (my calc: G ~ a² at given load, front uncertain by half the zone).

---

## 5. Benchmarks with full data

### 5.0 Closed forms used

b = width, h = thickness of one arm, a = crack length, L = half span, E = E11.

- **Simple beam theory**, DCB: P = b·sqrt(Gc·E·h³/12)/a.
- **Corrected beam theory** (Reeder, NASA, https://ntrs.nasa.gov/api/citations/20040085979/downloads/20040085979.pdf, eq. 1-5, page image checked):
  - χ = sqrt{E11/(11·G13)·[3 − 2(Γ/(1 + Γ))²]}, Γ = 1.18·sqrt(E11·E22)/G13
  - GI = 12·PI²·(a + χh)²/(b²h³E), GII = 9·PII²·(a + 0.42χh)²/(16·b²h³E)
  - δI = 8·PI·(a + χh)³/(b·h³E), δII = PII·[2L³ + 3(a + 0.42χh)³]/(8·b·h³E) (the paper prints b² here, a misprint: the units do not fit)
  - DCB: PI = P, PII = 0. ENF: PI = 0, PII = P.
  - MMB with lever c: PI = P(3c − L)/(4L), PII = P(c + L)/L, displacement of the lever end = (3c − L)/(4L)·δI + (c + L)/L·δII.
  - SLB, equal arms, lower arm unsupported: PI = P/4, PII = P (my derivation).
  - "Finite element analyses have demonstrated that these correction factors model the specimen response accurately".
- **Growth curve of a DCB** (my calc): P²·δ = const while the crack grows, for any root flexibility. One point fixes the whole branch.

How well corrected beam theory reproduces the published finite-element values (my calc):

| Case | First point | Growth branch |
|---|---|---|
| DCB T800/924, two codes | 91.43 N at 2.013 mm against 92.335 N at 1.98 mm (−1.0 %) | codes −0.2 to +0.6 % from the curve |
| DCB T300/1076, 2-D | 62.09 N against 62.0 N (+0.1 %) | code +0.3 to +0.8 % above the curve |
| DCB T300/1076, 3-D centre | +2.4 % | beam theory +2.5 to +3.7 % |
| ENF (Abaqus) | 1486.6 N against 1526 N (−2.6 %) | beam theory −1.4 to −2.0 % at equal crack length, up to a = 45.7 mm |
| MMB 20 / 50 / 80 % | 126.6 / 379.0 / 725.2 N, −1.5 / −0.3 / −2.0 % against the mean of two codes | against Abaqus at equal displacement, before the crack reaches mid-span: −1.9 to +0.2 % for 20 and 50 %; −9.6 to −2.5 % for 80 %, where the curve is almost vertical and a small shift moves the load a lot |
| SLB C12K/R6376 | +0.3 % | beam theory −0.7 to −2.9 % at equal crack length, −1.7 to −4.6 % at equal displacement |

### 5.1 One interface element

- One element (or one pair of springs), openings prescribed: pure opening, pure sliding, and fixed directions with 20, 50, 80 % mode II. With one stiffness for both modes GII/GT = β²/(1 + β²), so β = 0.5, 1, 2.
- Targets: area under the traction curve = Gc of eq. (35), peak resultant traction = K·δ0 of eq. (33).

| GII/GT | 0 | 0.2 | 0.5 | 0.8 | 1 |
|---|---|---|---|---|---|
| Gc AS4/PEEK, η 2.284 | 0.9690 | 0.9880 | 1.1230 | 1.4195 | 1.7190 |
| Gc IM7/8552, η 2.1 | 0.2120 | 0.2311 | 0.3431 | 0.5637 | 0.7740 |

- Also: unload at half damage and reload (straight line to the origin), and press together after failure (full K).

### 5.2 DCB loaded by end moments: exact in mode I and in mode II

**Sources:** Škec, Alfano, Jelenić, Int. J. Fract. 215 (2019), open access, https://doi.org/10.1007/s10704-018-0324-5, PDF https://bura.brunel.ac.uk/bitstream/2438/17643/1/FullText.pdf; Rask, Sørensen 2012, https://backend.orbit.dtu.dk/ws/files/33438757/Determination_of_the_J_integral.pdf, eq. (9), page image checked; Goutianos, Sørensen, https://backend.orbit.dtu.dk/ws/files/128101991/The_Application_of_J_Integral.pdf.

- Mode I: Mmax = sqrt(E·I·b·Gc) (Škec eq. 93); "Mmax and Gc are independent of the beam theory used".
- Both modes, equal arms of height H (my calc from eq. 9 of Rask and Sørensen): J = [21(M1² + M2²) − 6·M1·M2]/(4·E'·B²·H³). Opposite moments (mode I): J = 12M²/(E'B²H³). Equal moments (mode II): J = 9M²/(E'B²H³).
- "the J integral result is independent of crack length, giving stable crack growth under any mode I - mode II combination"; "The equation for the J integral is independent of the crack length and the details of the cohesive zone."
- **So the plateau moment is exact for every strength, stiffness and law shape.** There is no better first test.

Data (Škec): H = 6, B = 25 mm, E = 70 GPa, ν = 1/3, Gc = 1 N/mm (the same value for mode II is my choice), a0 = 30 mm, length 200 mm. My proposal for the loading: rigid end faces, prescribed rotation, free axial motion.

| Plateau moment per arm, N·mm (my calc) | Plane stress | Plane strain |
|---|---|---|
| Mode I | **28 062** | 29 765 |
| Mode II | **32 404** | 34 369 |

Mesh: the zone is 11 mm at 15 MPa and 5 mm at 60 MPa, so 1 mm elements suffice.

### 5.3 DCB with exact cohesive solution (Škec, Alfano, Jelenić)

- Data as 5.2, end forces instead of moments, strength 7.5 to 120 MPa, δf = 2Gc/σ, δ0 = 0.01·δf, shear factor 5/6. Plane stress. Displacement Δ = total opening at the load line.
- Closed form (Timoshenko arms, bilinear law). I solved the paper's equations; the results agree with the values printed in its figures.

| Strength MPa | Peak N | at Δ mm | Zone mm | F at Δ = 2 mm | F at Δ = 3 mm |
|---|---|---|---|---|---|
| 7.5 | 596.2 | 1.269 | 16.68 | 485.9 | 396.1 |
| 15 | **663.6** | 1.038 | 11.38 | 484.6 | 395.4 |
| 30 | **719.8** | 0.890 | 7.56 | 484.0 | 395.1 |
| 60 | **763.7** | 0.796 | 4.86 | 483.7 | 394.9 |
| 120 | 795.7 | 0.736 | 2.98 | 483.6 | 394.9 |
| fracture mechanics, eq. (114) | 847.8 | 0.650 | - | - | - |

- The table shows point 3 of section 0: the peak moves by 25 %, the growth load by 0.5 %.
- Solid elements have a softer root than Timoshenko arms (0.669·h against 0.516·h): about −2.7 % on the peak, nothing on the growth branch (my calc).
- Published check: 2000 beam elements of 0.1 mm.

### 5.4 DCB T800/924 (NAFEMS): two codes, beam theory and a test

**Sources:** NASA/CR-2012-217588 (Krueger), https://ntrs.nasa.gov/api/citations/20120012955/downloads/20120012955.pdf, Table I, Figs. 1, 22, 23; summary paper https://ntrs.nasa.gov/api/citations/20140002898/downloads/20140002898.pdf. Original: Davies, "Benchmarks For Composite Delamination", NAFEMS publication R00084, 2002 (not free, not opened).

- [0]24, B = 30.0, 2h = 3.0, 2L = 150.0, a0 = 30.0 mm; T800/924 of section 1.5, GIc = 0.281 N/mm. ±δ/2 at the ends of the arms, no support drawn at the far end, plane strain.
- Published model: six elements through 2h, Δa = 0.5 mm at the front.
- **Printed: Pcrit = 92.335 N at δcrit = 1.98 mm.**

| δ mm (plot) | 1.98 | 2.30 | 2.64 | 3.38 | 4.22 / 4.24 | 5.17 | 6.18 | 7.31 / 7.33 | 8.52 / 8.55 | 9.70 |
|---|---|---|---|---|---|---|---|---|---|---|
| Ansys, N | 92.4 | 85.7 | 80.0 | 70.9 | 63.3 | 57.2 | 52.5 | 48.2 | 44.6 | 41.8 |
| Abaqus, N | 92.4 | 85.8 | 80.1 | 70.4 | 63.2 | 57.2 | 52.1 | 48.1 | 44.4 | - |

- Test points (plot), mm: N: 2.60: 86.4, 3.25: 73.6, 4.06: 67.2, 4.93: 57.6, 6.07: 54.4, 7.10: 49.6, 8.40: 43.2, 9.32: 38.4, 10.73: 38.4, 12.25: 33.6. They scatter by −9.6 to +7.4 % around beam theory (my calc). "The experiments exhibited only a negligible amount of fiber bridging".
- Strength is not printed. Benchmark choice: 30 MPa, zone 1.6 mm, expected peak 0.967 · 92.335 = 89.3 N (my calc). Mesh: 0.3 mm.

### 5.5 DCB T300/1076 (Krueger): 2-D and 3-D values

**Sources:** NASA/TM-2008-215123 (3-D, Abaqus C3D8I, VCCT at the centre of the width) and CR-2012-217588 Fig. 14 (2-D, Ansys PLANE182).

- [0]24, B = 25.0, 2h = 3.0, 2L = 150.0, a0 = 30.0 mm, GIc = 0.1703 N/mm.

| δ/2 mm, 2-D (plot) | 0.758 | 0.852 | 0.952 | 1.003 | 1.283 | 1.591 | 1.935 | 2.313 | 2.724 | 3.162 |
|---|---|---|---|---|---|---|---|---|---|---|
| P N | 62.0 | 58.6 | 55.4 | 53.9 | 47.8 | 43.0 | 38.9 | 35.7 | 32.8 | 30.5 |

| δ/2 mm, 3-D centre (plot) | 0.750 | 0.795 | 0.842 | 0.890 | 0.939 | 0.988 | 1.261 |
|---|---|---|---|---|---|---|---|
| P N | 60.65 | 58.87 | 57.09 | 55.47 | 53.93 | 52.47 | 46.23 |

- At the same opening the 2-D loads are 3.0 to 4.4 % higher (my calc). The report explains it: "The observed discrepancy occurred because solid brick elements were used in the original benchmarking study"; it "was practically eliminated when the benchmark example was recreated in Abaqus/Standard® using enhanced plane strain elements". **Compare a plane strain strip with the 2-D row, a full-width 3-D model with the 3-D row.**
- One more 2-D point, 29.5 N at 3.697 mm, lies 5 % above the curve and is left out; I found no explanation.
- The text names 30.5 mm as the first crack length of the 2-D series, the drawing 30.0 mm. The plotted stiffness fits 30.1 mm (my calc).
- Benchmark strength 30 MPa (not printed), expected peak about 60.5 N (my calc). Mesh 0.25 mm.

### 5.6 ENF IM7/8552 (Krueger)

**Sources:** NASA/CR-2011-217305, https://ntrs.nasa.gov/api/citations/20110023248/downloads/20110023248.pdf (Abaqus, GIIc = 0.78) and CR-2012-217588 Figs. 27-28 (Ansys, GIIc = 0.774).

- [0]24, B = 25.4, 2h = 4.5, span 2L = 101.6, a0 = 25.4 mm. Supports: w = 0 at the cracked end, u = w = 0 at the other, displacement w at mid-span. Contact between the arms; friction is not mentioned in the reports. Plane strain, six elements through 2h, Δa = 1.0 mm (Abaqus; 0.5 and 0.25 mm were also tried).
- **Printed: 1526 N at 1.42 mm (Abaqus), 1535 N at 1.42 mm (Ansys).** Then snap-back to about 1.30 mm.

| w mm (Abaqus, plot) | 1.420 | 1.323 | 1.299 | 1.323 | 1.392 | 1.536 | 1.965 | 2.446 | 3.008 | 3.702 | 4.620 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Q N | 1525.4 | 1282.4 | 1104.3 | 968.1 | 865.5 | 804.7 | 899.0 | 1016.3 | 1165.1 | 1368.3 | 1653.3 |
| crack mm | 25.4 | 30.4 | 35.5 | 40.6 | 45.7 | 50.8 | 55.9 | 60.9 | 66.0 | 71.1 | 76.2 |

| w mm (Ansys, plot) | 1.424 | 1.299 | 1.396 | 1.544 | 1.977 | 2.463 | 3.028 | 3.730 | 4.661 |
|---|---|---|---|---|---|---|---|---|---|
| Q N | 1533.9 | 1108.8 | 868.8 | 809.3 | 909.9 | 1026.5 | 1179.6 | 1383.0 | 1673.3 |

- At equal displacement the codes differ by 0.4 to 0.9 % for w ≥ 1.965 mm.
- **Targets on the growth branch (mean of both codes): 1019.4 N at 2.446 mm, 1169.7 N at 3.008 mm, 1371.6 N at 3.702 mm.**
- Strengths are not printed. Benchmark choice: 30 / 57.3 MPa (matched, section 1.6). Expected (my calc): growth +0.9 to +1.2 %, peak about 1350 N at 1.31 mm. **The printed 1526 N is not a target for a cohesive run.**
- Mesh: 0.5 mm (zone 3.5 mm).

### 5.7 MMB IM7/8552 at 20, 50, 80 % (Krueger)

**Sources:** NASA/CR-2012-217562, https://ntrs.nasa.gov/api/citations/20120007197/downloads/20120007197.pdf (Abaqus CPE4I) and CR-2012-217588 Figs. 38-50 (Ansys PLANE182).

- [0]24, b = 25.4, 2h = 4.5, span 2L = 100.8, total length 152.4, a0 = 25.4 mm. GIc = 0.212, GIIc = GIIIc = 0.774 N/mm, η = 2.1. Plane strain, six elements through 2h, Δa = 0.5 mm, large displacements.
- Lever c = 92.9 / 41.3 / 27.3 mm for GII/GT = 0.2 / 0.5 / 0.8, rigid; a lever weight is not mentioned. Same printed input in both codes.
- Without a lever model: upward force P·c/L at the cracked end of the upper arm, downward force P·(c + L)/L at mid-span, w = (c/L)·w_end,up + ((c + L)/L)·w_mid,down.

| GII/GT | Abaqus, printed | Ansys, printed |
|---|---|---|
| 0.2 | 128.5 N, 1.64 mm | 128.6 N, 1.65 mm |
| 0.5 | 385 N, 1.34 mm | 375 N, 1.33 mm |
| 0.8 | 751 N, 1.65 mm | 729 N, 1.63 mm |

Critical points (plot), w mm: P N

- 20 %, Abaqus: 1.640: 128.6, 1.853: 109.7, 2.154: 95.8, 2.522: 84.9, 2.963: 76.3, 3.362: 72.2 (lowest), 3.566: 73.4, 3.956: 76.3, 4.706: 78.9, 5.618: 81.6, 6.522: 85.0, 7.441: 88.3
- 20 %, Ansys: 1.644: 128.6, 1.871: 109.3, 2.179: 95.4, 2.560: 84.9, 3.008: 76.7, 3.416: 72.1, 3.643: 73.2, 4.064: 75.9, 4.846: 78.5, 5.796: 81.2, 6.832: 84.7, 7.828: 88.2
- 50 %, Abaqus: 1.344: 384.3, 1.364: 328.6, 1.450: 286.5, 1.591: 253.6, 1.771: 227.2, 1.912: 217.2 (lowest), 2.139: 228.6, 2.386: 245.7, 2.507: 254.3, 3.255: 296.5, 4.378: 366.5, 5.929: 467.2, 8.349: 645.0
- 50 %, Ansys: 1.330: 374.9, 1.370: 323.5, 1.470: 282.9, 1.624: 253.2, 1.818: 226.3, 1.998: 217.2, 2.239: 228.6, 2.506: 246.3, 2.633: 254.3, 3.482: 296.9, 4.833: 369.8, 6.604: 474.3
- 80 %, Abaqus: 1.651: 750.5, 1.584: 635.3, 1.598: 549.6, 1.664: 484.8, 1.785: 433.4, 1.905: 415.3 (lowest), 2.112: 437.2, 2.346: 469.6, 2.460: 485.8, 3.229: 576.2, 4.057: 667.7, 4.953: 765.8, 6.023: 899.1
- 80 %, Ansys: 1.624: 728.7, 1.584: 622.9, 1.617: 544.8, 1.711: 483.9, 1.851: 436.3, 1.992: 419.1, 2.252: 444.8, 2.506: 479.1, 2.627: 494.4, 3.576: 593.4, 4.365: 666.7, 5.354: 772.5, 6.651: 908.7

**The references themselves differ.** At equal displacement Ansys is within ±1.7 % of Abaqus for 20 %, but −3.1 % at 2.507 mm, −3.7 % at 3.255 mm and −7.0 % at 5.929 mm for 50 %, and −2.7 % at 2.460 mm, −3.3 % at 3.229 mm and −6.3 % at 6.023 mm for 80 % (my calc). I found no explanation in the report. So the target is the mean of both codes, at points where they still agree:

| GII/GT | w mm | Target N (mean) | Half spread | Expected with 30 / 57.3 MPa (my calc) |
|---|---|---|---|---|
| 0.2 | 2.522 | **85.4** | 0.6 % | +1.2 to +1.8 % |
| 0.2 | 4.706 | **78.5** | 0.6 % | +0.4 to +0.7 % |
| 0.5 | 2.507 | **250.4** | 1.6 % | −1.4 % |
| 0.5 | 3.255 | **291.0** | 1.9 % | −1.2 % |
| 0.8 | 2.460 | **479.4** | 1.4 % | −1.9 % |
| 0.8 | 3.229 | **566.7** | 1.7 % | −0.1 % |

- Strengths are not printed. Benchmark choice: 30 / 57.3 MPa. Expected peaks (my calc): 124.4 / 360.3 / 686.5 N.
- Mesh: 0.2 mm for 20 %, 0.25 mm for 50 %, 0.5 mm for 80 %.
- What a wrong mixed-mode law does here: a straight line between GIc and GIIc instead of B-K gives Gc(0.2) = 0.324 instead of 0.231 (+40 %, my calc), about +29 % in load on the growth branch (P ~ Gc^(3/4)).

### 5.8 SLB C12K/R6376, [0]24 (Krueger)

**Source:** CR-2012-217588, Table III, Figs. 3, 11, 34 (Ansys PLANE182).

- B = 25.4, two arms of 2.032 mm, span 2L = 177.8, a0 = 34.29 mm. GIc = 0.341, GIIc = 1.286 N/mm, η = 3.39. Three-point bending; "only the upper arm was supported" at the cracked end. "The layup, however, was changed from multi-directional to unidirectional ([0]24)" against the 2008 report.
- **Printed: Qcrit = 408 N at 2.88 mm.** Unstable under displacement control at first.

| w mm (plot) | 2.878 | 2.827 | 2.781 | 2.764 | 2.807 | 2.908 | 3.051 | 3.242 | 3.472 | 3.737 | 4.034 | 4.362 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Q N | 407.6 | 387.1 | 360.5 | 323.8 | 293.8 | 269.5 | 249.1 | 231.9 | **217.2** | **203.8** | **192.4** | 181.9 |

- Mode ratio 0.40 to 0.42 along the way (my calc). The text gives 35.3 mm as the first crack length, the drawing 34.29 mm; the plotted stiffness fits 34.4 mm (my calc). Use 34.29 mm.
- Strengths are not printed. Benchmark choice 30 / 58.3 MPa. The beam model gives +4.6 / +3.4 / +2.1 % against this curve at 3.472 / 3.737 / 4.034 mm, and +8.3 / +7.6 / +7.0 % against beam theory at the same displacement (my calc). **A correct program should land between +2 and +8 %; a value below the curve points to an error.** Peak about 412 N at 3.0 mm.
- The excess comes from the changing mode mix (section 1.6): with one toughness and one strength for all modes the beam model lies 2.5 to 4 % below the curve, like beam theory (−3.4 to −4.6 %) (my calc).
- Mesh 0.25 mm (zone 1.25 mm).
- A second SLB series (IM7/8552, arms 2.19 mm and 2.19 or 4.39 mm, B = 20.32, 2L = 101.6 mm, https://ntrs.nasa.gov/api/citations/20190033119/downloads/20190033119.pdf) refers to an earlier paper for the toughness. Beam theory fits it within −0.7 to +1.0 % with 0.212 / 0.774 / 2.1 and −5.3 to −4.3 % with 0.21 / 0.78 / 2.57 (my calc). Which set was used is **NOT CONFIRMED**; it stays a spare case.

### 5.9 DCB T300/977-2 against a test

**Sources:** TM-2002-211737 and TM-2005-213547.

- (0°)24, 150 mm long, 20 mm wide, two arms of 1.98 mm, a0 = 55 mm. Use GIc = 0.352 N/mm, τn = 60 MPa, K = 1e6 N/mm³.
- **Test: mean maximum load 62.52 N.** NASA's prediction of 2002: 63.11 N (1 mm elements, other data set).
- Test curve (plot), δ mm: N: 1.0: 14.7, 2.0: 28.0, 3.0: 41.7, 4.0: 55.7, 4.70: 62.2 (peak), 6.0: 59.7, 7.9: 50.3, 10.0: 45.0, 12.0: 41.7, 14.0: 38.2, 15.9: 35.4.
- NASA's converged run (0.125 mm) peaks at 57.0 N, 9 % below the test; its initial slope is softer than the test (11.2 against 13.8 N/mm), which moves the peak down the growth curve (my reading). Beam theory gives 63.1 N at 4.35 mm, and 62.2 N with 60 MPa (my calc). On the growth branch the test lies 7 to 11 % above fracture mechanics with 0.352 N/mm (my calc).
- Mesh: 0.25 mm gives +1.4 % (table in section 2.2).

### 5.10 AS4/PEEK: DCB, ENF and MMB tests

**Source:** TM-2002-211737, Tables 3 to 5.

- [0], 102 mm long, 25.4 mm wide, arms of 1.56 mm, half span 51 mm. Data of section 1.5, K = 1e6 N/mm³.

| GII/GT | a0 mm | Gc measured | Lever tested / simulated mm | **Test N** | NASA cohesive N | Corrected beam theory with the tested lever (my calc) |
|---|---|---|---|---|---|---|
| 0 (DCB) | 32.9 | 0.969 | - | **147.11** | 153.27 | 138.5 (−5.9 %) |
| 0.2 | 33.7 | 1.103 | 97.4 / 109.4 | **108.09** | 86.95 | 103.1 (−4.6 %) |
| 0.5 | 34.1 | 1.131 | 42.2 / 44.4 | **275.35** | 236.60 | 273.1 (−0.8 %) |
| 0.8 | 31.4 | 1.376 | 27.6 / 28.4 | **518.66** | 479.86 | 495.1 (−4.5 %) |
| 1 (ENF) | 39.3 | 1.719 | - | **733.96** | 695.94 | 749.8 (+2.2 %) |

- NASA simulated **other lever lengths** than tested, because the weight of the lever was not modelled. That explains most of its 19.6 % error at 20 %: about 14 % from the lever, 6 % from the B-K fit (my calc). Use the tested levers. The lever weight is not printed (**NOT CONFIRMED**).
- Finite strength lowers the peaks further: expected about 135 N (DCB), 699 N (ENF) (my calc).
- Published mesh: 150 interface elements along × 4 across. Zone 1.26 mm in opening, 3.95 mm in sliding; use 0.25 mm.

### 5.11 Ansys VM248, DCB of Alfano and Crisfield

**Sources:** https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/ans_vm/Hlp_V_VM248.html, listing …/ans_vm/Hlp_V_VM248TXT.html, Mechanical version …/en/wb_vm/wbvt_VM-WB-MECH-090.html. Published results, read only.

- E11 = 135.3, E22 = E33 = 9.0, G12 = 5.2 GPa, ν12 = ν13 = 0.24, ν23 = 0.46. Length 100, a0 = 30, **total** height 3, width 20 mm. ±10 mm at the end nodes, the end x = 100 mm clamped. Exponential law: 25 MPa, 0.004 mm. Plane strain, 0.5 mm elements.
- Target 60.00 N at 1.00 mm; Ansys 60.063 to 60.110 N; Mechanical 60.069 N.
- For a bilinear law: Gc = e·25·0.004 = 0.2718 N/mm, τn = 25 MPa. Expected peak 59.7 N at a total opening of 2.02 mm (my calc), so the shape of the law does not matter at the 1 % level here.
- **Trap:** the second target, 24.00 N at 10 mm, is no crack growth value. The crack has reached the clamp and two cantilevers bend: 23.5 to 24.3 N for lengths of 99 to 98 mm (my calc). Do not use it.
- The interface data of the original paper are **NOT CONFIRMED** (closed).

### 5.12 Abaqus Example 1.4.7, isotropic DCB

**Sources:** https://ceae-server.colorado.edu/v2016/books/exa/ch01s04aex57.html, decks https://ceae-server.colorado.edu/v2016/books/eif/dcb_cohelm_2d.inp and dcb_vcct_2d_1.inp.

- 9.0 × 1.0 in, two arms of 0.2 in, E = 8.0e6 psi, ν = 0.3; GIc = GIIc = 0.8 lb/in, strengths 800 psi, K = 8.5e10 psi/in; a0 = 4.23 in (my calc from the node numbers). End x = 9 in clamped. Half opening up to 0.16 in. 90 × 4 CPE4 per arm, one row of COH2D4.
- Figure 1.4.7-12 (by eye): crack closure peak 16.2 lb at 0.073-0.077 in; cohesive elements 15.0 lb at 0.083 in; all methods 10.7 lb at 0.16 in.
- Own calculation: cohesive peak 14.6 to 14.7 lb at 0.084 in, growth 13.51 / 12.34 / 11.42 / 10.68 lb at 0.10 / 0.12 / 0.14 / 0.16 in.
- "All of the methods predicted nearly the same debond growth after debond onset. But the responses predicted using cohesive elements or surface-based cohesive behavior are not strictly linear before debond onset".
- Zone 0.45 in, so the published 0.1 in elements give about 4 in the zone.

### 5.13 Supporting cases, not scored

- **AS4/3501-6 MMB** (Song et al. 2008): 100 mm span, b = 25.5, arms 2.3, a0 = 27, lever 52.8 mm; strengths 24.2 / 63.7 MPa, K = 228 000 N/mm³. Curves over the lift of the upper arm end (by eye, enlarged figure): analytical 180.7 N at 0.507 mm, 155.5 at 0.686, 136.6 at 0.889, 128.5 at 1.0; user element 168.7 N peak, 152.1 at 0.688, 124.6 at 0.992. Valuable because strengths are printed. **The report calls it 20 % mode II; beam theory gives 36 %**, with 184 N at the start, which fits the figure (my calc).
- **Two-crack laminate**, Abaqus Benchmark 2.7.1, https://ceae-server.colorado.edu/v2016/books/bmk/ch02s07ach166.html (tests of Robinson 1999): 200 × 20 × 3.18 mm, 24 plies as 12 / 2 / 10, cracks of 40 mm at the mid-plane and 20 mm two plies below; E1 = 115.0, E2 = 8.5, G12 = 4.5 GPa, ν12 = 0.29; 3.3 / 7.0 MPa, 0.33 / 0.80 N/mm, power law α = 1. By eye: test peak 54 N at 3.7 mm; Abaqus cohesive 47.5 N at 4.3 mm; crack closure 56 N at 4.2 mm. Later the test is "underpredicted by approximately 30%". Good for showing crack 2 opening after crack 1, too rough for a limit.
- **FM-300M sandwich splice** (NASA): predicted 125 kN against tests of 109 and 113 kN; too complex.

### 5.14 Single-lap adhesive joints with test loads

**Chuang, Su, Liang, Polymers 2024, 16, 964** (CC BY), https://doi.org/10.3390/polym16070964

- Adherends [0]16 carbon/epoxy, 2.4 mm thick, 100 mm long, 25 mm wide; overlap 25 mm; adhesive 0.1 mm. One end held in x and y over 25 mm, the other in y and pulled. E11 = 109, E22 = E33 = 8.819, G12 = G13 = 4.315, G23 = 3.2 GPa, ν12 = ν13 = 0.342, ν23 = 0.38. Adhesives of section 1.5; K = E/t, G/t: 18 500 / 5 600 (2015) and 48 900 / 15 600 N/mm³ (AV138) (my calc). Plane strain.
- **Tests: Araldite 2015 "from about 9150 N to 10,750 N", AV138 "from about 6500 N to 7500 N".** The tests come from Li et al., Eng. Fract. Mech. 281 (2023) 109141 (closed).
- Published runs: the ductile 2015 falls inside the range with 0.5, 0.15 and 0.05 mm elements. The brittle AV138 is too high with 0.5 mm; with zero-thickness and surface laws 0.15 and 0.05 mm differ little; the 0.1 mm thick layer needs 0.05 mm. Crack closure is far off for 2015 and "very slightly" above the tests for AV138. My reading: the joint has no starter crack, and the zone of 2015 is long.
- Reason seen from section 2.2: zone 8 mm for 2015, 1.1 mm for AV138 (my calc).

**Chen et al., Materials 2022, 15, 8013** (CC BY), https://pmc.ncbi.nlm.nih.gov/articles/PMC9694882/

- [0/90]4s laminate, 100 × 25 × 2.4 mm, overlap 12.5 mm, LORD 320/322. Tests 5091.36, 5371.08, 5563.76 N, mean 5342.07 ± 237.53 N. Published simulation 7.83 % off. The B-K exponent and the bond thickness of the tests are not printed, so it is supporting only.

**T-peel:** no open test with complete input was found. Not covered.

---

## 6. Recommended approach for this program

### 6.1 Solvers

| Role | Solver | Element and method | Why independent |
|---|---|---|---|
| A, today | own static solver on scikit-fem assembly | second-order or enhanced solids, zero-thickness interface elements, secant iteration with one load factor (2.5) | own element and law routines, own mesh, static |
| B, today | OpenRadioss / OpenCourant | 8-node bricks, `/MAT/LAW117` + `/PROP/TYPE43`, own contact, explicit in time | other code, other element, other contact, dynamic instead of static |
| C, when plan item S1 is done | Code_Aster `CZM_TURON` | joint elements, PILOTAGE PRED_ELAS | third code; can follow snap-back; then replaces A or joins it |
| D, check of the law | crack closure in CalculiX | elastic, fixed crack front | fracture mechanics, no cohesive law at all |

- A and B use the same published law (section 1.2). Their agreement proves the numbers, **not the law**. The law is proven only by the MMB and SLB cases and by check D.
- FEniCSx could replace scikit-fem in role A. It should not be a second partner next to it if the same interface routine is used in both.
- Use different meshes in A and B, not only different codes.

### 6.2 How to build the runs

1. Mode ratio from the current openings, quadratic onset, B-K by default, power law as an option.
2. K = 50·E3/t for plies, E/t and G/t for an adhesive; two stiffnesses by the rule of section 1.6 where the code allows it, otherwise matched strengths.
3. Interface elements with nodal (Newton-Cotes) integration; doubled nodes; contact in compression.
4. Solver A: no viscosity. Linear kinematics are enough for C1 to C8: linear beam theory follows the published curves (table in 5.0). Coarse steps to the onset, fine steps to the peak, then growth points. Report when the solution jumps ("the crack grows suddenly here").
5. Solver B: smooth velocity ramp; Idel = 4; contact after deletion; kinetic energy written with the loads; load curve filtered only for display.
6. Benchmarks as a plane strain strip (one element wide, side faces held). User models in 3-D.
7. `/MAT/LAW117` needs hexahedra in the bond layer. Swept meshes on plates and laps are direct. Whether a hexahedral bond layer tied to tetrahedral bodies keeps the accuracy is open (section 10).

### 6.3 Results to show

Peak load and displacement; load-displacement curve of both solvers; opened area; map of the damage; mode ratio along the front; interface energy; and one sentence on what was verified, for example: "Two solvers agree within 5 % on the same law and data. Your material data were not verified."

---

## 7. Benchmark list with limits, fixed on 2026-12-25 before any run

"Growth" = load at the given displacement while the crack grows. Each solver must pass on its own.

| No. | Benchmark | Reference | Limit | Reason for the limit |
|---|---|---|---|---|
| C1 | One interface element, 0 / 20 / 50 / 80 / 100 % mode II (5.1) | areas of the table in 5.1 | 0.5 % static, 2 % explicit | no mesh, no structure; only step size and time-step noise remain |
| C2 | DCB with end moments, mode I and II, 15 and 60 MPa (5.2) | 28 062 and 32 404 N·mm, plane stress | 2 % | exact for every strength; the published mesh error with 4 elements in the zone is 1.4 % |
| C3 | Škec DCB, 15 / 30 / 60 MPa (5.3) | growth 484 N at 2 mm, 395 N at 3 mm; peaks 663.6 / 719.8 / 763.7 N | growth 3 %, peak 5 % | exact; solids have a softer root, −2.7 % on the peak only, plus 1.4 % mesh |
| C4 | DCB T800/924, 2-D (5.4) | growth 70.7 N at 3.38, 57.2 N at 5.17, 44.5 N at 8.53 mm; peak 89.3 N at 30 MPa | growth 4 %, peak 5 % | two codes agree within 0.8 %, beam theory within 0.6 %; mesh 1.4 %; peak carries my strength factor 0.967 |
| C5 | DCB T300/1076 (5.5) | 2-D: 55.4 N at 0.952, 47.8 N at 1.283, 38.9 N at 1.935 mm. 3-D: 53.93 N at 0.939, 46.23 N at 1.261 mm | 2-D 4 %, 3-D 6 % | 2-D as C4; the 3-D reference is the value at the centre of the width, a full-width run averages over the front |
| C6 | ENF IM7/8552, 30 / 57.3 MPa (5.6) | growth 1019.4 / 1169.7 / 1371.6 N at 2.446 / 3.008 / 3.702 mm | 5 % | codes 0.4 % from their mean, expected +1.2 %, mesh 1.4 %, swing after the jump in the explicit run |
| C7 | MMB IM7/8552, 20 / 50 / 80 %, 30 / 57.3 MPa (5.7) | 85.4 and 78.5; 250.4 and 291.0; 479.4 and 566.7 N | 8 % | sum of: law and strength 2.3 %, beam model against 2-D 2.5 %, codes 1.9 % from their mean, mesh 1.4 %; a straight-line law would be about 29 % off at 20 % |
| C8 | SLB C12K/R6376, 30 / 58.3 MPa (5.8) | growth 217.2 / 203.8 / 192.4 N at 3.472 / 3.737 / 4.034 mm | 10 % | sum of: law with changing mode mix up to 8.3 %, mesh 1.4 %; one published code only. Expected sign: above the curve |
| C9 | Ansys VM248 (5.11) | peak 60.0 N at ±1.0 mm | 5 % | other law shape (expected 59.7 N), mesh 1.4 %; end value not used |
| C10 | Abaqus 1.4.7 isotropic DCB (5.12) | cohesive peak 15.0 lb; 10.7 lb at 0.16 in | 5 % | read by eye (2 to 3 %), own values 14.6-14.7 and 10.68 lb |
| C11 | T300/977-2 test (5.9) | 62.52 N; 45.0 N at 10 mm | peak 10 %, growth 15 % | the test lies 7 to 11 % above fracture mechanics; NASA's converged run is 9 % low |
| C12 | AS4/PEEK tests, tested levers (5.10) | 147.11 / 108.09 / 275.35 / 518.66 / 733.96 N | 15 % | B-K fit up to 6 % in load, finite strength 2 to 7 %, lever weight unknown |
| C13 | Single-lap joints (5.14) | 9150-10 750 N (Araldite 2015), 6500-7500 N (AV138), elements ≤ 0.15 mm in the bond | inside the range, widened by 5 % at each end | test scatter is the range itself; exponent not printed; published zero-thickness runs differ little below 0.15 mm |
| C14 | Crack closure on fixed cracks (section 4) | table in section 4, mean where two codes are given; GII/GT only for the MMB | load 3 %, G 6 %, GII/GT ± 0.02 | published codes up to 1.5 % from their mean in load, beam theory up to 2.9 %; G goes with the square of the load |

- **Gate:** C1 to C8 must pass in both solvers, and C14 in the crack closure tool, before the study may show VERIFIED. C9 to C13 are outside checks; one that fails is reported in the documentation with its number, and the study stays unverified for that class of joint.
- Four targets are not printed anywhere as numbers. C1 and C2 are published formulas evaluated by me, C3 is my solution of published equations (checked against the paper's figures), and the peak in C4 is the published peak times my strength factor. The targets of C6 and C7 are means of two published curves.
- The strengths for C4 to C8 are **numerical choices of mine**, not material data. They are matched (section 1.6) and low enough for 0.2 to 0.5 mm elements.
- None of these limits may be widened after a run. A failed case is a finding.

### Checks in every user run

| Check | Limit | Reason |
|---|---|---|
| Solver A against B, peak and growth load | 5 % | each solver may be 2 to 3 % off the exact cases C2 and C3, so two correct ones can differ by about 5 % |
| Elements in the measured zone (0 < d < 1) | ≥ 5 good, 3 to 4 with a note, < 3 refused | 4 elements +1.4 %, 2 elements +7 % (section 2.2) |
| Interface energy = opened area × Gc(mode ratio) | 5 % | the definition of the law |
| Energy balance | 2 % | Abaqus names 1 % as usual for explicit runs; 2 % leaves room for contact |
| Kinetic / internal energy, outside a marked jump | < 5 % | lower end of the published 5 to 10 % rule |
| Half the element length, and half of K | peak changes < 3 % | the mesh rule above gives 1.4 % |
| Artificial viscosity | none | section 2.4 |
| Crack closure on the final front, zone ≤ 10 % of the crack | GT/Gc = 1 ± 10 % | front uncertain by half a zone |
| Mode II share between 10 and 90 %, matched strengths not possible | note "mixed-mode load uncertain by about 6 %" | published spread of strength pairs, section 1.6 |

---

## 8. What the user must give

| Input | If missing |
|---|---|
| The bonded faces or the ply interface, and the starter crack if there is one | refuse |
| Elastic constants and lay-up of the adherends | refuse |
| GIc and GIIc with source | refuse; no default from a "similar" material |
| B-K exponent η or power-law α | refuse for mixed mode; not needed for pure modes |
| Normal and shear strength with source | refuse without a starter crack; with one, run with matched strengths chosen from the mesh (2.3) and show the growth load only |
| Adhesive thickness, E and G | refuse for a glue line |
| GIIIc | taken equal to GIIc and shown as an assumption |
| Supports, the pulled face, largest displacement | refuse; a load instead of a displacement gives the peak only |

The data sets of section 1.5 can be offered as a library with their sources. Sets with an unprinted value stay incomplete there.

---

## 9. Cases to refuse, with the reason for the window

1. No toughness given: "The load at which a bond line opens depends on the toughness. It cannot be guessed."
2. Fewer than 3 elements in the zone and no lowering of the strength possible: "The mesh is too coarse for this bond. The load would come out too high."
3. Gc < τ²/(2K): "Strength, stiffness and toughness do not fit together."
4. Load-controlled run past the peak.
5. Crack leaving the given interface: kinking, ply cracks, change of the ply interface.
6. Yielding adherends, or an adhesive whose softening shape matters (long plateau) with a single bilinear law. A tough film adhesive may need two superposed laws.
7. Fatigue, creep, rate, temperature and moisture effects on the bond.
8. Dominant tearing (mode III): no accepted criterion (section 1.2).
9. The two solvers differ by more than 5 %, or the crack closure check fails: show both curves, no VERIFIED.
10. Very large bonded areas where 3 elements per zone exceed the memory: offer the lowered strength for growth from a crack only.

Always state: no friction between the faces, no fibre bridging. Bridging raises test loads during growth, so tests may lie above the curve.

---

## 10. Open questions

1. **CZM_TURON on Windows has not been run.** The package exists; its cohesive tests are not part of the packagers' Windows tests.
2. **Rule for two stiffnesses** (section 1.6): derived here, consistent with NASA's working strength pair, not tested with separate Kn and Ks. C7 and C8 decide.
3. **Changing mode mix in 2-D solids.** The error budgets of C7 and C8 rest on a beam model. It reproduced a published element within 1 % for matched strengths, but differed by 6 to 7 % for the two unmatched pairs. Whether solids show the same +7 % on the SLB is unknown until the first run. The limits stay as they are whatever that run gives.
4. **Swing after the sudden jump** in explicit ENF, MMB and SLB runs: how long until the load settles, and whether damping is needed. The comparison points lie after the jump for that reason.
5. **Hexahedral bond layer on tetrahedral bodies** in OpenRadioss: accuracy unknown. Until tested, only sweepable adherends.
6. **Rigid lever of the MMB**: as a rigid body in OpenRadioss, as a force pair in solver A. Both must give the same start stiffness.
7. **Why the two published codes drift apart** by up to 7 % on the MMB growth branch with the same input.
8. T-peel and curved 3-D fronts: no reference found.

---

## Appendix A. Sources that could not be read

| Source | State |
|---|---|
| Alfano, Crisfield 2001 (origin of VM248) | closed; the repository entry https://bura.brunel.ac.uk/handle/2438/2585 holds no full text |
| Davies, NAFEMS R00084 (2002) | not free; data and test points read through NASA/CR-2012-217588 |
| Li, Liu, Sun, Hou 2023 (lap joint tests) | closed; ranges read through the open Polymers paper |
| Robinson 1999 (two-crack tests) | read only through Abaqus |
| Turon et al. on mode-dependent penalty stiffness, Compos. Struct. 184 (2018) 506-511 | closed; abstract only |
| Krueger 2015, J. Compos. Mater. 49 (toughness of the second SLB series) | not opened |
| ASTM D5528, D6671, D7905 | licensed standards, not opened; formulas taken from the free NASA papers |
| Altair help pages of LAW59 and TYPE43 | 404 at the addresses tried |
| Pages answering 403 or a robot check | not worked around |

## Appendix B. Own calculations

- **B1 Corrected beam theory:** formulas of 5.0, compared with every published point (table in 5.0).
- **B2 Exact cohesive DCB:** the linear equations of Škec et al. solved for the undamaged and the damaged zone, crack growth when the tip opening reaches δf. Reproduces the values in the paper's figures (for example 663 N at 1.0 mm, 765 N at 0.8 mm).
- **B3 ENF beam model:** two Timoshenko arms with a shear cohesive law. With the ratio for 100 MPa it gives 698.8 N for the AS4/PEEK ENF against NASA's 695.94 N.
- **B4 Mixed-mode beam model:** two Timoshenko arms, nodal interface springs, law of section 1.2, secant iteration at given displacement, step 0.1 to 0.25 mm.
  - First version, arms without flexibility at the crack root: **failed** its check against the published AS4/3501-6 curves (4 to 16 % low). Discarded for mixed mode.
  - Second version: normal and shear flexibility added in series, sized only by the published corrections χh and 0.42χh, not by the result. Against the published user element at equal opening: −0.7 and +0.4 % for 24.2 / 63.7 MPa; −7.2 and −6.5 % for 24.2 / 86.9; +5.8 and +6.6 % for 24.2 / 39.2. Used only for matched strengths.
  - Two runs at 80 / 153 MPa had less than one 0.2 mm step in the zone and gave up to +15 %: the mesh rule at work, not used.
- **B5 Mode II plateau moment:** from eq. (9) of Rask and Sørensen with curvature κ = 12M/(E'BH³) for an arm and the joined section of height 2H.
- **B6 Viscosity:** the bilinear law integrated in time with dDv/dt = (D − Dv)/μ at constant opening rate.
- **B7 Growth exponent:** from P·a = const·sqrt(Gc) and δ ~ P·a³ follows P ~ Gc^(3/4)·δ^(−1/2) at given δ (long crack, DCB).
