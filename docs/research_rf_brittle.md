# Radio waves through walls, and brittle-fracture benchmarks: source-checked data

Researched 2026-12-10 for two SolverStudio studies:

- **Topic A:** a Wi-Fi/cell signal passing through a wall. It is solved with MEEP and openEMS and checked against the exact multilayer-slab transfer-matrix solution.
- **Topic B:** brittle fracture, covering the Kalthoff-Winkler impact, soda-lime glass shattering, and the published fragment data a DEM (Yade) model can be compared with.

## How to read this file

- **CONFIRMED:** read on a page or PDF opened in this session, and quoted word for word with its URL.
- **NOT CONFIRMED:** no opened source gave the value.
- **DERIVED (NOT CONFIRMED):** my own arithmetic from quoted formulas or coefficients. It is a cross-check for the app, not a source value.
- **GRAPH READING (NOT CONFIRMED):** read by eye from a plotted curve. No number is printed.
- **Equations** are transcribed from typeset PDFs. Superscripts are written `^`, subscripts `_`, fraction bars `/`, and square roots `√( )`. Symbols, spelling and typos are kept as printed; "[sic]" marks typos that matter.
- **Table cells** that sit side by side in a source table are separated by " \| " inside quotes.
- **Page references:** "p. N" is the page number printed on the page, and "PDF p. N" is the page of the file.
- **Checking:** the key tables and equations were checked against rendered page images of the PDFs, as well as against the extracted text.

---

## Topic A: radio waves through building walls

### A1. ITU-R P.2040 material table (Table 3)

**Source.** The version in force is Recommendation ITU-R P.2040-4 (09/2025), "Effects of building materials and structures on radio-wave propagation in the range of 1 MHz to 450 GHz".
- The ITU listing at https://www.itu.int/rec/R-REC-P.2040/en shows P.2040-4, 09/2025, as "In force". It shows P.2040-3 (08/2023) and all earlier versions as "Superseded".
- The title changed with this version: P.2040-3 and earlier are titled "... above about 100 MHz".
- Free PDF: https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.2040-4-202509-I!!PDF-E.pdf
- The table is in § 3 "Compilations of electrical properties of materials", Table 3, pp. 25-26 (PDF pp. 27-28).

**Caption, as printed:** "TABLE 3 Examples of material properties1". The footnote reads "1 Examples of measured electrical characteristics of different materials that could be in the same material class."

**Column headings, as printed:** "Material class \| Real part of relative permittivity [a \| b] \| Conductivity S/m [c \| d] \| Frequency range (GHz)".

Every row below is a quote of the printed row. Two values are printed with superscripts:
- "10^7" is printed as 10 with a superscript 7.
- "2.22×10^−17" is printed with a superscript −17.

| Material class | a | b | c | d | Frequency range (GHz) | Status |
|---|---|---|---|---|---|---|
| Vacuum (≈ air) | 1 | 0 | 0 | 0 | 0.001-100 | CONFIRMED |
| Concrete | 5.24 | 0 | 0.0462 | 0.7822 | 1-100 | CONFIRMED |
| Concrete | 5.17 | 0 | 0.0145 | 1.0900 | 110-330 | CONFIRMED |
| Brick | 3.91 | 0 | 0.0238 | 0.16 | 1-40 | CONFIRMED |
| Brick | 4.15 | 0 | 0.0006 | 1.5712 | 110-330 | CONFIRMED |
| Plasterboard | 2.73 | 0 | 0.0085 | 0.9395 | 1-100 | CONFIRMED |
| Plasterboard | 2.56 | 0 | 0.0001 | 1.7799 | 110-330 | CONFIRMED |
| Plasterboard | 2.65 | 0 | 0.0002 | 1.598 | 100-400 | CONFIRMED |
| Wood | 1.99 | 0 | 0.0047 | 1.0718 | 0.001-100 | CONFIRMED |
| Wood | 1.82 | 0 | 0.0040 | 1.0761 | 110-330 | CONFIRMED |
| Wood | 2.1183 | 0 | 0.0055 | 1.1113 | 100-400 | CONFIRMED |
| Glass | 6.31 | 0 | 0.0036 | 1.3394 | 0.1-100 | CONFIRMED |
| Glass | 5.79 | 0 | 0.0004 | 1.658 | 220-450 | CONFIRMED |
| Glass | 6.5767 | 0 | 0.0012 | 1.4697 | 100-400 | CONFIRMED |
| Clear Acrylic | 2.58 | 0 | 0.0001 | 1.6524 | 110-330 | CONFIRMED |
| Ceiling board | 1.48 | 0 | 0.0011 | 1.0750 | 1-100 | CONFIRMED |
| Ceiling board | 1.52 | 0 | 0.0029 | 1.029 | 220-450 | CONFIRMED |
| Ceiling board | 1.2567 | 0 | 0.00013 | 1.454 | 100-400 | CONFIRMED |
| Chipboard | 2.58 | 0 | 0.0217 | 0.7800 | 1-100 | CONFIRMED |
| Chipboard | 2.16 | 0 | 0.0023 | 1.359 | 100-200 | CONFIRMED |
| Plywood | 2.71 | 0 | 0.33 | 0 | 1-40 | CONFIRMED |
| Plywood | 1.94 | 0 | 0.0067 | 0.9982 | 110-330 | CONFIRMED |
| Plywood | 2.17 | 0 | 0.0063 | 1.045 | 100-400 | CONFIRMED |
| Marble | 7.074 | 0 | 0.0055 | 0.9262 | 1-60 | CONFIRMED |
| Marble | 7.94 | 0 | 0.0001 | 1.7330 | 110-330 | CONFIRMED |
| Marble | 8.62 | 0 | 0.0027 | 1.15 | 100-400 | CONFIRMED |
| Floorboard | 3.66 | 0 | 0.0044 | 1.3515 | 50-100 | CONFIRMED |
| Floorboard | 5.27 | 0 | 2.22×10^−17 | 7.3413 | 220 ≤ f < 300 | CONFIRMED |
| Floorboard | 5.27 | 0 | 0.0003 | 2.0298 | 300 ≤ f < 400 | CONFIRMED |
| Floorboard | 5.27 | 0 | 49.8726 | 0 | 400 ≤ f < 450 | CONFIRMED |
| Floorboard | 3.1575 | 0 | 0.001675 | 1.32775 | 100-400 | CONFIRMED |
| Vinyl tile | 3.62 | 0 | 0.0051 | 0.8422 | 1-40 | CONFIRMED |
| Carpet tile | 2.08 | 0 | 0.0009 | 0.8200 | 1-40 | CONFIRMED |
| Asphalt concrete | 4.83 | 0 | 0.0108 | 1.3969 | 1-40 | CONFIRMED |
| Metal | 1 | 0 | 10^7 | 0 | 1-100 | CONFIRMED |
| Very dry ground | 3 | 0 | 0.00015 | 2.52 | 1-10 only | CONFIRMED |
| Medium dry ground | 15 | −0.1 | 0.035 | 1.63 | 1-10 only | CONFIRMED |
| Wet ground | 30 | −0.4 | 0.15 | 1.30 | 1-10 only | CONFIRMED |

**Usage rules printed with the table** (same PDF, pp. 25-26). All CONFIRMED.

- Validity ranges: "The frequency ranges given in Table 3 are not hard limits but are indicative of the measurements used to derive the models. The exceptions are the three ground types where the 1-10 GHz frequency limits must not be exceeded."
- Loss tangents: "The loss tangents of all the dielectric materials in Table 3 are less than 0.5 over the frequency ranges specified. The dielectric limit approximations for the attenuation rate given in equations (24) and (27) can therefore be used to estimate the attenuation of an electromagnetic wave through the materials."
- Where the data come from: "Data from eight sets of material electrical properties (a total of more than 90 separate characteristics) given in the open literature have been collated, converted to a standard format and grouped into material categories."
- Frequency dependence (§ 2.1.3, p. 9): "In practice for many materials, the value of ε' is constant from DC up to around 5-10 GHz after which it begins to fall with frequency."

**Previous version (P.2040-3).** CONFIRMED.
- Source: P.2040-3 (08/2023), https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.2040-3-202308-S!!PDF-E.pdf, Table 3, p. 24.
- Its Table 3 is titled "Material properties" and has 17 rows: Vacuum, Concrete 1-100, Brick 1-40, Plasterboard 1-100, Wood 0.001-100, Glass 0.1-100, Glass 220-450, Ceiling board 1-100, Ceiling board 220-450, Chipboard 1-100, Plywood 1-40, Marble 1-60, Floorboard 50-100, Metal, and the three grounds.
- I compared every one of these rows with the P.2040-4 row for the same material and frequency range. All values are identical.
- P.2040-4 added the 100-450 GHz rows and the Clear Acrylic, Vinyl tile, Carpet tile and Asphalt concrete rows.

### A2. Equations as printed

Unless stated otherwise, the source is P.2040-4, https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.2040-4-202509-I!!PDF-E.pdf.

Note on where the slab formulas are: in P.2040-4 they are in **§ 2.2.2**, not § 3. § 3 holds the material table.

| What | As printed (transcribed) | Where | Status |
|---|---|---|---|
| Permittivity model | "ε′_r = a f^b (57)" | § 3, p. 25 | CONFIRMED |
| Conductivity model | "σ = c f^d (58)" ... "where f is frequency in GHz and σ is in S/m. (ε′_r is dimensionless.) The values of a, b, c and d are given in Table 3. Where the value of b or d is zero the corresponding value of ε′_r or σ is a or c respectively, and independent of frequency." | § 3, p. 25 | CONFIRMED |
| ε″ from σ (P.2040-4) | "If required, the imaginary part of the relative permittivity ε″_r can be obtained from the conductivity and frequency: ε″ = 17.98σ / f (59)" | § 3, p. 25 | CONFIRMED |
| ε″ from σ (P.2040-3, η notation) | "If required, the imaginary part of the relative permittivity η" can be obtained from the conductivity and frequency: η″=17.98σ/ f (59)". The same page has "η′ = a f^b (57)". | P.2040-3 § 3, p. 23, URL above | CONFIRMED |
| Complex permittivity | "In electromagnetics texts in general and in Recommendation ITU-R P.527-5, ε_rc is expressed as: ε_rc = ε′_r − jε″_r = ε/ε_o − jσ/(ωε_o) (10)" | § 2.1.2.4, p. 7 | CONFIRMED |
| Imaginary part | "ε″_r = σ/(ωε_o) (11)" | p. 7 | CONFIRMED |
| Practical units | "In practical units, equation (12) performs a conversion from ε″_r to σ: σ = 0.05563 ε″_r f_GHz (12)" | p. 7 | CONFIRMED |
| Time / sign convention | Eq. (4): "E = E_0 e^(j(ωt − k·r))". Also: "Note that the sign of the imaginary part of ε_rc is arbitrary and reflects the sign convention in equation (4)." Check each solver's time convention before mapping ε″ (not researched here). | pp. 4, 7 | CONFIRMED |
| Complex permittivity (SI) | "ε_c = ε − j σ/ω (9)" | p. 6 | CONFIRMED |
| Attenuation rate | "A_dielectric = 1 636 σ/√ε′ (27a)" and "A_conductor = 545.8 √(σ f_GHz) (27b)", with "A: attenuation rate in dB/m (with Δ in m)." | § 2.1.2.5, p. 9 | CONFIRMED |
| Air/material interface | "R_eTE = (cos θ − √(ε_rc − sin² θ)) / (cos θ + √(ε_rc − sin² θ)) (37a)"; "R_eTM = (ε_rc cos θ − √(ε_rc − sin² θ)) / (ε_rc cos θ + √(ε_rc − sin² θ)) (37b)"; "T_eTE = 2 cos θ / (cos θ + √(ε_rc − sin² θ)) (38a)"; "T_eTM = 2√ε_rc cos θ / (ε_rc cos θ + √(ε_rc − sin² θ)) (38b)"; "θ : angle of incidence"; "ε_rc : relative permittivity of the medium upon which the wave is incident." | § 2.2.1.5, p. 14 | CONFIRMED |
| Single-layer slab (exact, multiple internal reflections included) | "For a slab consisting of a single layer, that is, for which N = 1, and the foregoing method can be simplified to:" "R = R′(1 − exp(−j2q)) / (1 − R′² exp(−j2q)) (reflection coefficient) (43a)"; "T = (1 − R′²) exp(−jq) / (1 − R′² exp(−j2q)) (transmission coefficient) (43b)"; "q = (2π d/λ) √(ε_rc − sin² θ) (44)"; "d is the thickness of the building material, ε_rc is the complex relative permittivity, and R′ represents R_eTE or R_eTM, as given by equations (37a) or (37b) respectively, depending on the polarization of the incident E-field." | § 2.2.2.2, pp. 15-16 | CONFIRMED |
| Multi-layer slab, recursion | "Reflection coefficient for the slab can be calculated by applying equation (39) representing the reflection coefficient at the interface separating the n^th layer and the (n + 1)^th layer for n = N, N − 1, N − 2, ……, 0 with setting R_p(N + 1) = 0." "R_p(n) = [r_p(n) + R_p(n+1) exp(−2jγ_(n+1) d_(n+1))] / [1 + r_p(n) R_p(n+1) exp(−2jγ_(n+1) d_(n+1))], p = TE or TM (39)" | § 2.2.2.1, p. 15 | CONFIRMED |
| Multi-layer slab, Fresnel terms | "r_TE(n) = (√ε_rcn cos θ_n − √ε_rcn+1 cos θ_n+1) / (√ε_rcn cos θ_n + √ε_rcn+1 cos θ_n+1) (40a)"; "r_TM(n) = (√ε_rcn+1 cos θ_n − √ε_rcn cos θ_n+1) / (√ε_rcn+1 cos θ_n + √ε_rcn cos θ_n+1) (40b)" | p. 15 | CONFIRMED |
| Multi-layer slab, wavenumbers | "γ_n = k_n cos θ_n = k_0 √ε_rcn cos θ_n = k_0 √(ε²_rcn − (sin θ_0)²) (41a)" [sic: see Conflicts]; "Sin θ_n = sin θ_0 / √ε_rcn (41b)"; "k_n = (2π/λ) √ε_rcn (41c)"; "and λ is the free-space wavelength in metres." | p. 15 | CONFIRMED |
| Multi-layer slab, result | "R_p = R_p(0), p = TE, TM (42a)"; "T_p = ∏_(n=0)^(n=N) { exp{−jγ_n d_n}{1 + r_p(n)} / {1 + r_p(n) R_p(n+1) exp{−2jγ_(n+1) d_(n+1)}} }, p = TE, TM (42b)" | p. 15 | CONFIRMED |
| Layer set-up | "It is assumed that the slab is in air, and for calculation purposes this is designated as layers 0 and N + 1, with relative permittivity 1 and width 0." | p. 14 | CONFIRMED |
| ABCD (transfer-matrix) form | "R = (B/Z_0 − CZ_0) / (2A + B/Z_0 + CZ_0) (60a)"; "T = 2 / (2A + B/Z_0 + CZ_0) (60b)"; product of layer matrices "[A B; C D] = [A_1 B_1; C_1 D_1] ... [A_m B_m; C_m D_m] ... [A_N B_N; C_N D_N] (61a)"; "A_m = cos(β_m d_m) (61b)"; "B_m = jZ_m sin(β_m d_m) (61c)"; "C_m = j sin(β_m d_m)/Z_m (61d)"; "D_m = A_m (61e)"; "β_m = k_m cos(θ_m) = k_m [1 − sin² θ_0/ε_rcm]^(1/2) (61f)"; "k_0 = 2π/λ (61g)"; "k_m = k_0 √ε_rcm (61h)"; "Z_m = 120π/(√ε_rcm cos θ_m) TE polarisation (62a)"; "Z_m = 120π cos θ_m/√ε_rcm TM polarisation (62b)"; "ε_rc0 = ε_rcN+1 = 1 (63a)"; "Θ_0 = θ_N+1 = θ (63b)"; "Z_0 = Z_N+1 (63c)". Also: "This alternative method produces exactly the same results as that given in § 2.2.2.1." | Attachment 1, pp. 27-28 | CONFIRMED |
| dB of a coefficient | "The change in signal level in decibels due to reflection or transmission is thus given by 10 log(\|R_S\|) or 10 log(\|T_S\|) where R_S and T_S stand for either reflection or transmission S-vector coefficient in equations (34a) to (35b)." | § 2.2.1.4, p. 13 | CONFIRMED |
| Worked example in the Recommendation | "Figures 4 to 7 show examples of results from equation (42a) for a single concrete slab at 1 GHz with four incidence angles. The same results may be obtained from equations (43a) and (43b). The electrical properties for concrete are taken from Table 3." The examples are given only as plots (see A3). | § 2.2.2.3, p. 16 | CONFIRMED |

### A3. Benchmark numbers for single walls and slabs

| Value | Units | Conditions | Source URL + exact quote | Status |
|---|---|---|---|---|
| 16 (std. dev. 2.5) | dB | Concrete slab, 10 cm thick; 3.5 GHz (sweep 3.34-3.66 GHz); 0° incidence; anechoic chamber, Tsinghua University | Report ITU-R P.2346-6 (06/2026, in force per https://www.itu.int/pub/R-REP-P.2346), PDF https://www.itu.int/dms_pub/itu-r/opb/rep/R-REP-P.2346-6-2026-PDF-E.pdf, § 7, pp. 32-33.<br>"For the concrete material, 50 cm width × 100 cm length × 10 cm thickness concrete slab is tested. The test environment is an anechoic chamber in Tsinghua University, Beijing, China."<br>Table 14: "Centre frequency \| 3.34-3.66 GHz, granularity is 0.02 GHz"; text: "Incident angle is 0°."<br>Table 15 "Loss due to coated glass and concrete slab at 0 incident angles", row: "3.5 GHz \| 16 \| 2.5 \| 20 \| 1.5 \| 25 \| 4" under "Concrete slab (10 cm thickness) Mean (dB) \| Standard deviation (dB) \| Concrete slab (20 cm thickness) Mean (dB) \| Standard deviation (dB) \| Coated glass office (10 mm thickness) Mean (dB) \| Standard deviation (dB)" | CONFIRMED |
| 20 (std. dev. 1.5) | dB | Concrete slab, 20 cm thick; otherwise as above | Same Table 15 row. Table 12: "Thickness of the concrete slab \| 10 cm and 20 cm". | CONFIRMED |
| 25 (std. dev. 4) | dB | Coated office glass, measured in place, 3.5 GHz, 0°. Glass build-up: "Total 10 mm (two 2 mm glass plus 6 mm inner gap)" | Same Table 15 row. Table 13 gives the build-up. Text: "Note that 7 cm width metal pillars connect adjacent glass panels." | CONFIRMED |
| Interior gypsum wallboard: Vertical 0.485 / 0.910 / 0.562; Horizontal 0.555 / 0.603 / 0.281 | dB (transmission loss) | Normal incidence; 2.4 / 3.5 / 5.8 GHz; CRC anechoic chamber; sample size "1.22 m wide by 1.22 m long" for "the bulk" of samples. **Thickness is not stated.** | P.2346-6 § 19.7, Table 50, p. 158.<br>Caption: "Transmission loss for perpendicular incidence (θ = 0°) for the various building materials tested at CRC."<br>Row: "Interior gypsum wallboard \| Vertical \| 0.485 \| 0.910 \| 0.562 ..." and "Horizontal \| 0.555 \| 0.603 \| 0.281 ...". Table 50 also lists plywood, OSB, cement board, glass and wall sections; for these too the thickness is not given. | CONFIRMED (value); thickness NOT CONFIRMED |
| Concrete Type 1 ("Plain Concrete: Mixture 1"), received magnitude relative to free space, 0.5-2.0 GHz. Fit: "Received Signal Magnitude (relative to free space) = M0+M1*F+M2*F^2+M3*F^3+M4*F^4+M5*F^5+M6*F^6, where F is the frequency in GHz." | dB | Nominal thickness 102 mm (C14L), 203 mm (C18L), 305 mm (C112L). Horns 2 m apart with a metal isolation barrier and a window. | NIST NISTIR 6055 (Stone, Oct. 1997), https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nistir6055.pdf, Table 4.4b, p. 83.<br>Mean-curve coefficients M0..M6:<br>C14L: "-7.9286E+00 \| 5.3499E-01 \| -1.2311E+01 \| 9.3891E+00 \| -8.4422E-01 \| -1.4187E+00 \| 3.9117E-01", R "0.99999"<br>C18L: "-1.9516E+01 \| 1.2151E+01 \| -4.3788E+01 \| 4.7941E+01 \| -2.5801E+01 \| 6.5042E+00 \| -5.7868E-01", R "1"<br>C112L: "-1.9320E+01 \| -2.7660E+01 \| -3.0002E+01 \| 1.0578E+02 \| -9.4379E+01 \| 3.5923E+01 \| -5.1097E+00", R "0.9995"<br>Caption: "Nominal thicknesses: C14L = 102 mm; C18L = 203 mm; C112L = 305 mm" | CONFIRMED |
| Concrete Type 1, 3.0-8.0 GHz. The table also prints M7-M9, so the fit is 9th order. | dB | Nominal thickness 102 mm (C14H), 203 mm (C18H), 305 mm (C112H) | Same report, Table 4.4d, p. 85. Mean-curve coefficients M0..M9:<br>C14H: "3.3110E+01 \| -8.8319E+01 \| 5.3943E+01 \| -1.6053E+01 \| 2.0035E+00 \| 1.3960E-01 \| -8.4168E-02 \| 1.2014E-02 \| -7.9082E-04 \| 2.0626E-05"<br>C18H: "1.6811E+02 \| -3.2842E+02 \| 2.0689E+02 \| -6.6763E+01 \| 1.0358E+01 \| -7.4879E-02 \| -2.5409E-01 \| 4.3347E-02 \| -3.1547E-03 \| 8.9365E-05"<br>C112H: "6.7802E+01 \| -2.2797E+02 \| 1.4618E+02 \| -4.6098E+01 \| 6.1910E+00 \| 3.9922E-01 \| -2.7700E-01 \| 4.27E-02 \| -3.0410E-03 \| 8.6331E-05"<br>Caption: "C14H = 102 mm; C18H = 203 mm; C112H = 305 mm". All R values are "1". | CONFIRMED (see Conflicts: caption says F^6; C112H M7 has only 3 digits) |
| dB definition used by NIST | — | — | Same report, § 2.1, p. 14: "The decimal amplitude may easily be converted to decibels (dB): A(dB)=20*log10(A[decimal]) Eq(2.1.27)" | CONFIRMED |
| ≈ 90 | dB | 305 mm concrete, 8 GHz | Same report, § 5.0 Summary, p. 183: "A one milliwatt signal penetrating a 305 mm thick concrete wall will undergo a loss of approximatey 90 dB at 8 GHz." ("approximatey" as printed) | CONFIRMED |
| Linear fit of transmission coefficient against slump: 1.0 GHz "y = 0.28943 + -0.00042377x R= 0.76263"; 1.5 GHz "y = 0.27064 + -0.00056787x R= 0.7763" (x = slump in mm) | decimal amplitude | 102 mm plain concrete, all eight mixes | Same report, Figure 5.1, p. 183: "Signal attenuation versus slump relationship considering all eight concrete mixtures at two representative discrete frequencies (1.0 and 1.5 GHz) for 102 mm thick plain concrete specimens." | CONFIRMED |
| Concrete 60 mm: 53. Glass 12 mm: 39; glass 16.5 mm: 57. Wood 17.6 mm: 41; wood 8.8 mm: 21. Plaster board 21.9 / 12.4 / 9.5 mm: 23 / 14 / 7. | dB (penetration loss) | **300 GHz** (outside Wi-Fi/cell bands) | P.2346-6 § 40, Table 120 "Measured frequency \| 300 GHz (CW)". Table 122 "Penetration loss for building materials", p. 388, rows: "Concrete \| 60 \| 53", "Glass \| 12 \| 39", "Glass \| 16.5 \| 57", "Wood \| 17.6 \| 41", "Wood \| 8.8 \| 21", "Plaster board \| 21.9 \| 23", "Plaster board \| 12.4 \| 14", "Plaster board \| 9.5 \| 7". Fig. 371 legend: "Glass (3.81 dB/mm)", "Wood (2.36 dB/mm)", "Plaster board (1.04 dB/mm)". | CONFIRMED |
| ≈ −34 to −35 at 1.0 m; ≈ −7.5 at 0.2 m | dB (transmission coefficient amplitude) | P.2040-4 Fig. 6: concrete slab, 1 GHz, TE, 0° (red curve) | P.2040-4 p. 17, "FIGURE 6 Transmission coefficient for a concrete slab at 1 GHz, TE polarisation". Read off the plot; no number is printed. | GRAPH READING (NOT CONFIRMED) |
| Building entry loss model coefficients (building classes, **not** materials or thicknesses). Traditional: "12.64 \| 3.72 \| 0.96 \| 9.6 \| 2.0 \| 9.1 \| −3.0 \| 4.5 \| −2.0". Thermally-efficient: "28.19 \| −3.00 \| 8.48 \| 13.5 \| 3.8 \| 27.8 \| −2.9 \| 9.4 \| −2.1" (columns r s t u v w x y z) | dB model | ~0.08-100 GHz, statistical | ITU-R P.2109-2 (08/2023, in force per https://www.itu.int/rec/R-REC-P.2109/en), https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.2109-2-202308-I!!PDF-E.pdf, Table 1, p. 4.<br>Eq. (1): "L_BEL^omni(P) = 10log(10^(0.1A(P)) + 10^(0.1B(P)) + 10^(0.1C)) dB". Eqs. (2)-(10): "A(P) = F^−1(P)σ1 + μ1", "B(P) = F^−1(P)σ2 + μ2", "C = −3.0", "μ1 = L_h + L_e", "μ2 = w + x log(f)", "σ1 = u + v log(f)", "σ2 = y + z log(f)", "L_h = r + s log(f) + t (log(f))^2", "L_e = 0.212 \|θ\|".<br>Scope: "The method is not site-specific" and "The model makes no attempt to separate the loss suffered by a signal penetrating the exterior wall and the attenuation suffered in the path through the building." | CONFIRMED; not a single-wall benchmark |

### A4. Cross-checks I computed (DERIVED, NOT CONFIRMED)

These numbers are my arithmetic, not source values.

**Check 1: P.2040-4 concrete row (a = 5.24, b = 0, c = 0.0462, d = 0.7822).**
- Method: eqs. (57)-(59) and (27a); slab transmission from eqs. (37a), (43b) and (44) at normal incidence, with loss = −20 log10|T| (air on both sides).
- The method reproduces the P.2040-4 Fig. 6 worked example: 34.39 dB for 1.0 m at 1 GHz, against the graph reading of about 34-35 dB.

| f (GHz) | σ (S/m) | ε″ | A_dielectric (dB/m) | Loss, 0.10 m slab (dB) | Loss, 0.20 m slab (dB) |
|---|---|---|---|---|---|
| 1.0 | 0.04620 | 0.8307 | 33.02 | 5.33 | 7.79 |
| 2.4 | 0.09163 | 0.6865 | 65.49 | 8.10 | 14.57 |
| 3.5 | 0.12309 | 0.6323 | 87.97 | 10.36 | 19.03 |
| 5.8 | 0.18272 | 0.5664 | 130.59 | 14.45 | 27.54 |

**Check 2: the NIST concrete Type 1 mean polynomials (A3), evaluated.**

| Curve | Thickness | Received magnitude (dB) by frequency |
|---|---|---|
| C14L | 102 mm | −12.19 at 1 GHz; −14.86 at 2 GHz |
| C18L | 203 mm | −23.09 at 1 GHz; −28.56 at 2 GHz |
| C112L | 305 mm | −34.77 at 1 GHz; −35.96 at 2 GHz |
| C14H | 102 mm | −23.45 at 3 GHz; −23.11 at 3.5 GHz; −24.14 at 5.8 GHz |
| C18H | 203 mm | −46.31 at 3 GHz; −46.59 at 3.5 GHz; −51.21 at 5.8 GHz |
| C112H | 305 mm | −73.27 at 3.5 GHz |

The low-band values agree with the NIST Figure 4.4b curves and the high-band values with Figure 4.4d, by eye. Do not evaluate C112H above about 4 GHz: at 8 GHz it gives −60.5 dB, while the plotted curve shows about −89 dB (see Conflicts).

---

## Topic B: brittle fracture benchmarks and data

### B1. Kalthoff-Winkler experiment (edge-notched plate hit by a projectile)

I did **not** open the original Kalthoff & Winkler (1987) or Kalthoff (2000, Int. J. Fract. 101, 1-31). Every value below comes from open-access papers that reproduce the test. Short names used in the table:

- **Geelen:** Geelen, Liu, Hu, Tupek, Dolbow, "A phase-field formulation for dynamic cohesive fracture", https://arxiv.org/pdf/1809.09691, § 5.6, pp. 20-23.
- **Zhou:** Zhou, Rabczuk, Zhuang, "Phase field modeling of quasi-static and dynamic crack propagation: COMSOL implementation and case studies", https://arxiv.org/pdf/1902.05922, § 4.6, pp. 19-24.
- **Ren:** Ren, Zhuang, Rabczuk, "Dual-horizon peridynamics: A stable solution to varying horizons", https://arxiv.org/pdf/1703.05910, § 6, pp. 14-17.
- **Liu:** Liu, Chen, Skelton, "An extended ordinary state-based peridynamics for non-spherical horizons", https://arxiv.org/pdf/2207.06497, § 5.3, pp. 15-16.
- **Partmann:** Partmann, Wieners, Ortiz, Weinberg, "Phase-Field Peridynamics" (April 13, 2026), https://arxiv.org/pdf/2604.09215, § 5.3, pp. 24-25.
- **Islam:** Islam, Shaw, "Numerical Modelling of Crack Initiation, Propagation and Branching under Dynamic Loading", https://arxiv.org/pdf/1905.03058, § 3.2.2, p. 19.

| Value | Units | Conditions | Source URL + exact quote | Status |
|---|---|---|---|---|
| Plate 100 wide × 200 high | mm | Full specimen | Partmann: "The plate has a width of 100 mm, a height of 200 mm, and a thickness of 9 mm, featuring two parallel pre-notches with a length of 50 mm and a cylindrical section diameter of 50 mm." Ren Fig. 19 labels the plate "0.2 m" × "0.1m". | CONFIRMED |
| Notch length 50; notches 50 apart, starting 75 from each end of the 200 mm edge | mm | Both notches on the impacted edge | Ren Fig. 19 labels "0.075m \| 0.05m \| 0.075m" along the 0.2 m edge, and "0.05m" for notch depth. Geelen: "The notches extend halfway through the plate width." Zhou Fig. 24 (half model): "100 mm" × "100 mm", "50 mm" notch at "75 mm". | CONFIRMED |
| Thickness 9 **or** 10 | mm | — | Partmann: "a thickness of 9 mm" (quote above). Ren: "the thickness of the specimen is 0.01 m." | CONFLICT; original not opened |
| Notch width | — | — | No opened source gives the physical notch width. Zhou models it: "The initial crack is modeled as a notch with a width of l0" (l0 = "3.9 × 10−4 m"), which is a modelling choice. | NOT CONFIRMED |
| Projectile | — | — | Islam: "A cylindrical projectile impacts a plate with two edge notches". Partmann: "a cylindrical section diameter of 50 mm" (quoted above). | CONFIRMED (diameter from one source only) |
| Projectile speed 32 **or** 33 | m/s | Brittle (low-speed) regime | Ren: "For a plate made of steel 18Ni1900 subjected to an impact loading at the speed of v0 = 32 m/s, brittle fracture was observed [38]." ([38] is Silling 2003.)<br>Geelen: "we are concerned with the load case where the impact velocity of the projectile is 33 m/s." | CONFLICT (both CONFIRMED as printed) |
| Applied velocity 16.5, ramped over 1 µs (Partmann: 10 µs) | m/s | Simulation boundary condition on the face between the notches | Geelen: "Assuming that the projectile has the same impedence as the specimen, we apply only half of its velocity. Following Belytschko et al. (2003), we therefore consider a velocity boundary condition applied to the notched area with magnitude v0 = 16.5 m/s, linearly ramped up from zero over a time interval of tR = 1 µs."<br>Zhou: "with v0 = 16.5 m/s and t0 = 1 µs."<br>Partmann: "with impact velocity v0 = 16.5 m/s and ramp time t1 = 10 µs." | CONFIRMED |
| Observed crack angle ≈ 70 | degrees | Low impact speed, brittle mode | Geelen: "For relatively low impact velocities, brittle fracture was observed with propagation angles of approximately 70° from the original crack plane. For higher impact velocities, failure was observed to occur due to shear localization originating from shear band formation ahead of the notch."<br>Ren: "The crack propagates from the end of the initial crack at an angle around 70° with respect to the initial crack direction." and "For relatively low speed impact (e.g. ≤30 m/s), the crack angle in [41,42] is approximately 70°." ([41] Kalthoff & Winkler, [42] Kalthoff 2003.) | CONFIRMED (secondary) |
| Material | — | — | Geelen: "The maraging steel used in the original experiments is modeled using the following material properties". Ren: "steel 18Ni1900" (as printed). No opened source prints "18Ni(300)". | "maraging steel" CONFIRMED; "18Ni(300)" NOT CONFIRMED |
| E = 190 | GPa | Used by all six papers | Geelen: "E = 190 GPa, ν = 0.3, Gc = 22.2 N/mm and ρ = 8000 kg/m3."<br>Zhou: "ρ = 8000 kg/m3, E = 190 GPa, ν = 0.3, Gc = 2.213 × 10^4 J/m2" (the paper says "from [24]", which is Borden et al. 2012, CMAME 217:77-95).<br>Partmann: "Young's modulus E = 190 000 MPa".<br>Islam Table 4: "8000 \| 190 \| 0.3" (ρ kg/m3 \| E GPa \| ν). | CONFIRMED |
| ν = 0.3 (phase-field, SPH, Partmann); 0.25 (bond-based / OSB peridynamics) | — | — | Geelen, Zhou, Partmann and Islam (quoted above) use 0.3.<br>Ren: "E = 190 GPa, ρ = 7800 kg/m3, ν = 0.25 and the energy release rate G0 = 6.9 × 10^4 J/m2".<br>Liu: "the Poisson's ratio ν = 0.25". | CONFLICT (model-dependent) |
| ρ = 8000 (Ren: 7800) | kg/m³ | — | Quotes above. Liu: "the mass density ρ = 8, 000 kg/m3". | CONFLICT (minor) |
| Gc = 22.2 N/mm = 2.213 × 10^4 J/m² (phase-field set). Others: 6.9 × 10^4, 222,170, 34,000 J/m² | J/m² | — | Geelen "Gc = 22.2 N/mm"; Zhou "Gc = 2.213 × 10^4 J/m2"; Ren "G0 = 6.9 × 10^4 J/m2"; Liu "G0 = 222, 170 J/m2"; Partmann "Gc = 34 kJ/m2". | CONFLICT (all CONFIRMED as printed) |
| Strength: σc = 1.733 GPa ("true" cohesive strength); 1.07 GPa (Borden 2012 reduced value) | GPa | — | Geelen: "The cohesive strength has a value of σc = 1.733 GPa." and "In that work [Borden et al. (2012)], the maximum uniaxial tensile strength was set to 1.07 GPa." | CONFIRMED |
| Wave speeds: vd = 5654, vs = 3022, vR = 2803 | m/s | Follow from E, ν, ρ above | Geelen: "This leads to dilatational, shear and Rayleigh wave speeds of vd = 5654 m/s, vs = 3022 m/s and vR = 2803 m/s, respectively." Zhou: "The Rayleigh wave speed of the plate is vR = 2803 m/s." | CONFIRMED |
| Simulated angles: 63; 65 (Borden); 63-67; 67; 56.1-76.1; ≈ 75; ≈ 70 | degrees | Simulations, for comparison | Geelen: "Our results indicate a crack propagation with an average orientation of approximately 63°... as well as the 65° result from the phase-field simulation of Borden et al. (2012)."<br>Zhou: "The crack angle versus the horizontal axis varies from 63° to 67°".<br>Liu: "the inclined angle of 67° (respect to the x axis)".<br>Ren Table 2: left/right angles from "56.1°" to "76.1°".<br>Islam: "approximately 75°".<br>Partmann: "approximately 70°". | CONFIRMED |
| Crack start: 26; ≈ 24; 20 | µs | Simulations | Zhou: "The crack starts to propagate at 26 µs." Liu: "the two pre-existing cracks start to grow from around t = 24 µs". Ren: "The crack starts to propagate at 20 µs." | CONFIRMED |
| Maximum crack speed 1658-1699 | m/s | Ren's peridynamics cases I-IV | Ren: "The maximum crack propagation speeds are 1669 m/s, 1658 m/s, 1699 m/s, 1664 m/s for Case I, II, III, IV, respectively. All of them are within the limit of 75% of Rayleigh speed." | CONFIRMED |
| K_IC equivalent to Gc = 22.2 N/mm: ≈ 68 (plane strain) / ≈ 65 (plane stress) | MPa√m | √(E·Gc/(1−ν²)) and √(E·Gc) with E = 190 GPa, ν = 0.3 | My arithmetic. No opened source states a toughness. | DERIVED (NOT CONFIRMED) |

### B2. Soda-lime (float) glass data

| Value | Units | Conditions | Source URL + exact quote | Status |
|---|---|---|---|---|
| K_IC = 0.75 ± 0.04 (air); 0.79 ± 0.02 (dry N2) | MPa√m | ASTM C1421; air at 35 %RH / 73 °F | Salem (NASA Glenn) & Jenkins, "Applying ASTM International C1421 to glasses and optical ceramics", Ceramic and Engineering Proceedings 2018 (42nd ICACC), https://ntrs.nasa.gov/api/citations/20180005170/downloads/20180005170.pdf (redirects to NASA's public S3 copy).<br>Table 4, "Fracture toughness (MPa√m) of glasses and optical materials via ASTM C1421": "Soda lime silicate \| 0.75 ± 0.04 (35/73) \| 0.79 ± 0.02 \| -6%" under "Air (%RH/°F ) \| Dry N2 \| %". | CONFIRMED |
| K_Ivb by test rate: 0.65 ± 0.02 (air) and 0.76 ± 0.01 (dry) at 0.005 mm/min; 0.67 ± 0.03 (air) at 0.01 mm/min; 0.74 ± 0.03 (air) and 0.79 ± 0.02 (dry) at 0.02 mm/min | MPa√m | Chevron-notched beam | Same paper, Table 2, "Soda Lime Silicate Glass": "0.005 mm/min \| ---- \| 0.65 ± 0.02 \| 0.76 ± 0.01", "0.01 mm/min \| ---- \| 0.67 ± 0.03 \| ----", "0.02 mm/min \| ---- \| 0.74 ± 0.03 \| 0.79 ± 0.02" (columns Water \| Air \| Silicone oil or HP N2).<br>Text: "For estimation of slow crack growth parameters, in which the inert strength and fracture toughness are combined to estimate the initial flaw size, a dry value is recommended." | CONFIRMED |
| Characteristic bending strength 45 | N/mm² (MPa) | Annealed float glass; EN 572-1 basis | AGC "Technical Data Sheet - Planibel" (11/2024), https://www.agc-yourglass.com/sites/default/files/2024-12/TDS_Planibel_1224_EN.pdf, § 3.2 "MECHANICAL PROPERTIES FOR SODA LIME SILICATE GLASS", p. 4: "Characteristic bending strength: f_g,kk 45 N/mm²" ("f_g,kk" as printed). The sheet lists "EN 572-1 – Glass in building – Basic soda lime silicate glass products – Part 1: Definitions". | CONFIRMED (EN 572-1 itself not opened) |
| Mean modulus of rupture 41 | MPa | Annealed; 50 % breakage probability; 60 s load; weathered in-service glass; failure from the surface, not the edge | Pilkington North America (NSG Group) Technical Bulletin ATS-129, 04/2025, https://www.pilkington.com/-/media/pilkington/site-content/usa/window-manufacturers/technical-bulletins/ats-129---properties-of-soda-lime-silica-float-glass.pdf, p. 1:<br>"Modulus of Rupture (MOR): tensile stress at fracture originating in the glass surface, not in the scored and cut glass edge, for 60-Second load duration on weathered, in-service, glass."<br>"Typical Mean MOR (50% Probability of breakage)": "Annealed \| 6,000 \| 41". | CONFIRMED |
| Design stress 19 | MPa | Annealed; 0.8 % breakage probability (8 in 1000) | ATS-129: "Typical Design Stress for 0.8% Breakage Probability": "Annealed \| 2,800 \| 19" (the column headers on this table also read "Mean MOR (psi) \| Mean MOR (MPa)").<br>Corroborated by NGA "Glass Technical Paper FM05-12 (2023)", https://www.glass.org/sites/default/files/2023-07/FM05-12_2023_Physical_Mechanical_Properties_Typical_Soda_Lime_Float_Glass.pdf, p. 2: "Annealed Glass \| 6,000 psi (41 MPa) \| 2,800 psi (19 MPa)" under "(mean) \| (design: 8 in 1000)", with "note a - These are approximate values for short load durations (under 1 minute) for undamaged glass in four-sided support." | CONFIRMED |
| E = 70 000 (AGC); 72 (Pilkington); 71.7 (NGA) | N/mm²; GPa | — | AGC: "Young's Modulus (modulus of Elasticity): E = 70 000 N/mm² (7 x 10^10 Pa)".<br>Pilkington: "Modulus of Elasticity (Young's) 10.4 x 10^6 psi (72 GPa)".<br>NGA: "Modulus of Elasticity for glass is ~ 10.4 x 10^6 psi (71.7 GPa)". | CONFIRMED (sources differ) |
| ν = 0.2 (AGC); 0.22 (Pilkington, NGA) | — | — | AGC: "Poisson Ratio: μ = 0,2" (printed with μ).<br>Pilkington: "Poisson's Ratio 0.22".<br>NGA: "~ 0.22". | CONFIRMED (sources differ) |
| ρ = 2500 | kg/m³ | AGC: at 18 °C | AGC: "Density (at 18°C): ρ = 2 500 kg/m³".<br>Pilkington: "Density 156 lb/ft³ (2500 kg/m³)".<br>NGA: "~ 156 lb/ft3 (2500 kg/m3)". | CONFIRMED |
| G = 29 166 (AGC); 30 (Pilkington); 29.6 (NGA) | N/mm²; GPa | — | AGC: "Shear Modulus: G = E/ [2 (1+ν)] ≈ 29 166 N/mm²".<br>Pilkington: "Modulus of Rigidity (Shear) 4.3 x 10^6 psi (30 GPa)", "Bulk Modulus 6.2 x 10^6 psi (43 GPa)".<br>NGA: "~ 4.3 x 10^6 psi (29.6 GPa)". | CONFIRMED |
| 1997 data for the glass NIST tested: E 72000 MPa, ν 0.23, density 2.53 g/cc, mean MOR 41 MPa, design value 19 MPa | as printed | Libbey Owens Ford (Pilkington) float glass, 5.7 / 12.5 / 18.6 mm thick | NISTIR 6055 (URL in A3), Table 3.5.2, p. 50, "Properties of soda-lime silica float glass (source: Libbey Owens Ford, Toledo, Ohio)":<br>"Modulus of Rupture in Flexure for 60-second Load Duration"; "Mean Value \| 41 MPa (6000 psi) Annealed"; "Typical Design Value (probability of breakage 0.8%) \| 19 MPa (2800 psi) Annealed"; "Modulus of Elasticity \| 72000 MPa (10,400,000 psi)"; "Poisson's Ratio \| 0.23"; "Density (nominal) \| 2.53 g/cc (158 lb/ft^3)". | CONFIRMED (older; differs from ATS-129 2025 on ν and density) |

### B3. Published fragment and crack-pattern data for comparison with a DEM model

| Value | Units | Conditions | Source URL + exact quote | Status |
|---|---|---|---|---|
| Measured fragment-area power law F(A) ∝ A^−β with β = 1.2 (glass) and β = 1.1 (alumina) | — | Square plates 100 × 100 mm; glass 1.0 mm thick (76 plates); hit edge-on by a steel block; fragments counted by scanner, glass cut-off A_cut = 1.61 mm² | dos Santos, Barbosa, Donangelo, Souza, "Experimental analysis of lateral impact on planar brittle material", arXiv:0911.4497, https://arxiv.org/pdf/0911.4497, pp. 2-5:<br>"We have used 232 square plates (10cm × 10cm) to study the properties of the breakup of thin brittle plates due to lateral impacts."<br>Table I: "Glass \| 1.0 \| 100.0 \| 0.246 \| 76" (Thickness mm \| Width mm \| Density (g/cm3) \| Quantity).<br>"a 12cm×5cm×2cm (length×height×width) steel block is attached to the external end of the piston rod."<br>"the smallest fragment's area studied in this case corresponds to Acut = 1.61 mm2."<br>"The exponent of the power law function used in this case is slightly larger than that obtained above and it corresponds to β = 1.2." | CONFIRMED |
| Glass breaking threshold 6.4 (alumina 8.1) | m/s | Same rig | Same paper, p. 3: "For our experimental setup, the threshold for the alumina plates is approximately 8.1 m/s and it is 6.4 m/s for the glass ones." | CONFIRMED |
| Mean fragment multiplicity, glass: ≈ 63 / 108 / 142 / 175 at 8 / 10 / 12 / 14 bar; block speed ≈ 6.7 / 8.1 / 9.0 m/s at 8 / 10 / 12 bar, above 9.5 m/s at 14 bar | count; m/s | Same rig. Large scatter: the error bars are the standard deviation of the distribution. | Same paper, Fig. 4 "Fragment multiplicity as a function of the initial cylinder pressure" and Fig. 2 "Relation between the applied pressure and the velocity of the collision block". Text: "These results show that the average fragment multiplicity increases steadily as a function of the pressure." Numbers are read off the plots; the last calibration point is ≈ 13.3 bar. | GRAPH READING (NOT CONFIRMED) |
| Cumulative fragment-mass exponent ≈ 1.0 (glass plates); 0.5 (glass tubes) | — | 0.1 mm glass plates, 30 × 30 mm (15) and 60 × 60 mm (10), sandwiched between steel plates and hit by a dropped brass weight; fragments weighed down to 0.01 g | Katsuragi, Sugino, Honjo, "Crossover of the weighted mean fragment mass scaling in 2D brittle fragmentation", https://arxiv.org/pdf/cond-mat/0409770, pp. 1-2:<br>"We broke 25 new glass plates. Fifteen were 30 mm × 30 mm × 0.1 mm in size, and ten were 60 mm × 60 mm × 0.1 mm in size."<br>"We also found that the scaling exponent of the cumulative fragment mass distribution depended on the manner of impact (loading conditions): it was 0.5 in the vertical sandwich experiment, and approximately 1.0 in the horizontal sandwich experiment."<br>"The glass tubes and plates corresponded to vertical and horizontal sandwich procedures, respectively."<br>"The scaling exponent crossed over at log µc ≃ −1.4." The drop height and impact energy are not given in the pages read. | CONFIRMED (impact energy NOT CONFIRMED) |
| Number of radial cracks grows as √(dimensionless impact velocity) | — | Glass (down to 0.15 mm) and PMMA (0.5-3.0 mm) plates; airgun steel/ceramic projectiles at 5-100 m/s | **Secondary** (Physics World news, 02 May 2013, on Vandenberghe, Vermorel, Villermaux, PRL 110, 174302, 2013), https://physicsworld.com/a/glass-obeys-a-cracking-good-law/. Quoted from the fetch tool's verbatim excerpts:<br>"Each individual experiment involved firing a projectile at a speed of between 5 m s–1 and 100 m s–1 at a plate" ... "and counting the number of cracks that emanate from the point of impact."<br>"Vandenberghe and colleagues found that, for both materials, the number of cracks increased in proportion to the square-root" ... "of a dimensionless impact velocity that is based on the material properties of the glass or the PMMA."<br>"This relationship was true for glass that was just 0.15 mm thick" ... "as well as PMMA plates varying in thickness from 0.5–3.0 mm."<br>The primary paper could not be opened (see Access problems). | CONFIRMED (secondary only) |
| Computed (2D discrete model) disc-disc impact: fragmentation threshold ηc = 0.36; mass exponent τ = 2.27 ± 0.05 at ηc; β = 0.11 ± 0.02; γ = 0.26 ± 0.02 | — | Two equal discs (Voronoi polygons joined by breakable beams); R = 10-30 cm; polygon size ≈ 1 cm; v0 = 200-3500 cm/s | Kun & Herrmann, "Transition from damage to fragmentation in collision of solids", https://arxiv.org/pdf/cond-mat/9810315 (Phys. Rev. E 59, 2623, 1999):<br>"simulations were performed varying the radius R of the particles between 10 and 30 cm. Note that the average size of the randomly shaped unbreakable polygons is 1cm."<br>"the position of which ηc = 0.36 coincides with the maximum of the energy release curve"<br>"The value of the exponent obtained at η = ηc is τ = 2.27±0.05."<br>"a power law with an exponent β = 0.11 ± 0.02"; "a power law with an exponent γ = 0.26 ± 0.02".<br>Definitions: "E0 = R²πρv0²" and "η = √(E0/Eb) ∼ v0/√Es".<br>Table I: "Failure elongation of a beam \| tǫ \| % \| 3", "Failure bending of a beam \| tΘ \| degree \| 4", "Surface energy \| Es \| erg \| 1.4 · 10^6", "Damage threshold \| Ed \| erg \| 1.7 · 10^8", "η0 \| 1 \| 0.08", "Range of velocities \| vo \| cm/s \| 200 - 3500". | CONFIRMED (simulation, not measurement) |
| Exponents from other experiments, as cited: gypsum balls 1.63, thin gypsum disks 1.08, gypsum rods 1.05; dropped glass rods 1.2 → 1.5; sandwiched glass/plaster plates hit by a projectile 1.5 → 1.7; egg shells 1.35 ± 0.02 | — | Other groups' experiments (Oddershede et al.; Ishii & Matsushita; Kadono; Wittel et al.), as cited | dos Santos et al. (URL above), pp. 1-2: "the power law exponent β = 1.63 was found for spherical gypsum balls, β = 1.08 for thin gypsum disks, and β = 1.05 for gypsum rods."; "glass rods were dropped from increasing heights, suggest that the power law exponent rises from β ≈1.2 to 1.5 as the violence of the impact increases (larger heights)."; "The fragment distribution is also given by a power law whose exponent increases from β = 1.5 to 1.7 according to the violence of the impact."; "whose exponent β = 1.35 ± 0.02". | CONFIRMED as cited (primaries not opened) |

**Conclusion for item 6.** I found no published benchmark of a *falling* glass plate that tabulates fragment count against drop height or impact energy.

The nearest usable data with numbers are:
- dos Santos et al.: glass-plate edge impact, with the threshold speed, the area exponent, and fragment multiplicity (plotted only).
- Katsuragi et al.: mass exponent only.
- Kun & Herrmann: simulated disc-impact statistics.

---

## Notes on conflicts and typos

1. **P.2040-4 typos.** None of these affect Table 3.
   - The vacuum permittivity is printed as "ε_o = 8.854 × 10^12 (F/m)" (§ 2.1.2.3, p. 5); the minus sign of the exponent is missing. The constants 0.05563 in eq. (12) and 17.98 in eq. (59) are consistent with 8.854 × 10^−12 (my arithmetic).
   - Eq. (41a) prints "k_0 √(ε²_rcn − (sin θ_0)²)". This conflicts with eq. (44), "√(ε_rc − sin² θ)", and with (41b)/(61f); use ε_rcn, not ε²_rcn.
   - § 2.2.2.1 still says "The relative permittivity of layer n is η_n", an η left over from P.2040-3.
   - Attachment 1 says the layers are "as illustrated in Fig. 5", but Fig. 5 is a TM reflection plot. The layer diagram is Fig. 3.
2. **Concrete loss differs by more than a factor of two between sources.**
   - The Table 3 concrete row gives about 10.4 dB (10 cm) and 19.0 dB (20 cm) at 3.5 GHz (DERIVED, A4).
   - P.2346-6 Table 15 measured 16 dB and 20 dB. The 10 cm → 20 cm increase there is only 4 dB, against the ≈ 8.8 dB per 10 cm implied by eq. (27a) (DERIVED).
   - P.2346-6 Table 12 says "10 cm and 20 cm", but the text says "The thickness is about 10 cm."
   - NIST 1997 measured ≈ 23 dB for 203 mm at 1 GHz (DERIVED from its polynomial; it agrees with its plot). The Table 3 model gives 7.8 dB (DERIVED).
   - No opened source explains the spread. Mix and moisture state are not compared across the reports.
   - For the app: check the solver against the exact slab formula with Table 3 inputs. Treat the measured walls as a spread, not as a single "truth".
3. **NIST concrete tables.**
   - The captions of Tables 4.4b/4.4d print the regression form up to "M6*F^6", but Table 4.4d also lists M7-M9; the high-band fit is 9th order.
   - C112H's M7 is printed as "4.27E-02" (3 significant digits). At 8 GHz the polynomial gives −60.5 dB (DERIVED), while the curve shows ≈ −89 dB, so do not evaluate C112H above ≈ 4 GHz.
   - The low band (0.5-2 GHz) and the high band (3-8 GHz) do not join up: 102 mm reads ≈ −14.9 dB at 2 GHz but ≈ −23.5 dB at 3 GHz (DERIVED). They used different horns and specimen labels (L vs H).
   - The § 5 summary percentages ("40%", "10%", "6%") do not say whether they are power or amplitude. Eq. (2.1.27) defines dB as 20 log10 of the decimal *amplitude*.
4. **Glass permittivity.** P.2040-4 gives glass a = 6.31 for 0.1-100 GHz. AGC's sheet gives "Dielectric constant: 7,6 at 1 000 Hz and 25°C". This is not a conflict (very different frequencies), but do not use the AGC value for RF.
5. **Kalthoff-Winkler.**
   - Projectile speed: 32 m/s (Ren, citing Silling) or 33 m/s (Geelen).
   - Thickness: 9 mm (Partmann) or 0.01 m (Ren).
   - ν: 0.3 (continuum and phase-field) or 0.25 (bond-based / OSB peridynamics, a model restriction).
   - ρ: 8000 or 7800 kg/m³.
   - Fracture energy has five printed values: 22.2 N/mm, 2.213 × 10^4, 6.9 × 10^4, 222,170 and 34,000 J/m². Liu's 222,170 is ten times the others; it may be a typo or deliberate, and the paper does not say.
   - Geelen's Fig. 23 labels the overall plate height "100 mm" even though its segments read 75 + 50 + 75 mm = 200 mm. Ren and Partmann give 200 mm.
   - Ren prints "steel 18Ni1900".
   - Phase-field results cluster at 63-67°, against the ≈ 70° observed.
6. **Glass mechanical data.**
   - E: 70 GPa (AGC, EN 572-1 basis) vs 72 GPa (Pilkington) vs 71.7 GPa (NGA).
   - ν: 0.2 vs 0.22 vs 0.23 (NIST 1997).
   - Density: 2500 kg/m³ vs 2.53 g/cc (NIST 1997).
   - The three strengths are different quantities: 45 MPa is the EN characteristic bending strength (AGC does not state the fractile), 41 MPa is the mean MOR (60 s, weathered), and 19 MPa is the design stress at 0.8 % breakage probability. Do not mix them.
   - The NASA 2017 slides (https://ntrs.nasa.gov/api/citations/20180000919/downloads/20180000919.pdf, slide 26) give soda-lime dry N2 toughness as "0.80 ± 0.01", against "0.79 ± 0.02" in the 2018 paper.
7. **dos Santos Table I.** The "Density (g/cm3)" column reads 0.246 (glass) and 0.380 (alumina). These cannot be volumetric densities, and the paper does not explain them.

## Access problems

| Site / URL | Problem | What I did |
|---|---|---|
| apps.dtic.mil: Borden et al. ICES Report 11-14 copy, https://apps.dtic.mil/sti/pdfs/ADA555337.pdf | HTTP 403 | Did not retry, and did not open the other DTIC search hits (ADA198643, ADA136054/55/57). A search summary suggested these are Kalthoff-Winkler reports; not verified. Used arXiv papers instead. |
| guardianglass.com: physical-properties page, https://www.guardianglass.com/us/en/why-glass/understand-glass/properties-of-glass/physical-properties | HTTP 403 | Used AGC, Pilkington and NGA instead. |
| hal.archives-ouvertes.fr: Vandenberghe et al. preprint, https://hal.archives-ouvertes.fr/hal-00857239/file/window.pdf | Anubis bot-protection page, "Access Denied" | Did not retry. Used the Physics World news report (secondary). |
| link.aps.org: PRL 110, 174302 abstract, https://link.aps.org/doi/10.1103/PhysRevLett.110.174302 | HTTP 403 | Did not retry. |
| www.itu.int: P.2346-6 PDF (34.8 MB) | The fetch tool's 10 MB limit, not a refusal; the site lists it as "Free Download" | Downloaded the same URL with curl at default settings (no user-agent change; server returned HTTP 200), then extracted the text locally. |
| arxiv.org/pdf/2203.06556 (SPH phase-field Kalthoff paper) | Fetch tool's 10 MB limit | Not read; other papers cover the same data. |
| www.itu.int: P.2040-3 under the "-I" (in-force) URL | HTTP 404, because the version is superseded | Opened the "-S" URL given above. |
| standards.iteh.ai: EN 572-1:2012 page | No preview content returned | EN 572-1 not opened; value taken from AGC's sheet, which cites it. |

As instructed, matweb.com, copper.org and web.archive.org (or any cache) were not used.

## Not found / not opened

- **Original Kalthoff experiment papers.** Neither Kalthoff & Winkler (1987) nor Kalthoff (2000, IJF 101:1-31) was opened. The values come from open-access papers that reproduce the test.
- **Kalthoff specimen details.** The physical notch width was not found. The thickness is unresolved: 9 mm (Partmann) or 10 mm (Ren). No opened source prints the designation "18Ni(300)".
- **Kalthoff fracture toughness.** No opened source states it; only fracture energies are given. The K_IC in B1 is DERIVED.
- **Glass standards.** EN 572-1 and ASTM E1300 were not opened (paywalled). The values come from producers and the trade association that cite them.
- **Glass K_IC.** None of the producer sheets opened (AGC, Pilkington, NGA) lists a fracture toughness. K_IC comes from NASA's ASTM C1421 data.
- **Falling glass plates.** No falling-glass-plate experiment with tabulated fragment count against drop height or energy was found (see the conclusion under B3).
- **Measured wall loss at 1-6 GHz.**
  - The only tabulated values with stated thickness in ITU texts are P.2346-6 Table 15 (3.5 GHz).
  - The P.2040-4 worked examples are plots only.
  - The CRC Table 50 values give no thickness.
- **Vandenberghe et al.** Plate-by-plate crack counts and the exact scaling formula were not read; only the news summary was available.

## Files saved by the fetch tool

I found **no** paywalled or licensed full copy containing personal or licensee details. Everything fetched is a free public document: ITU, NIST, NASA, arXiv, and the AGC, Pilkington and NGA sheets.
- The NIST report prints its authors' work e-mail addresses.
- The PDF metadata of the AGC, Pilkington and NGA sheets carries staff author names.
- Neither is a licensee watermark.

Raw copies are in:
- `C:\Users\MMATT\.claude\projects\C--Users-MMATT\e7b453ee-5aca-4414-a732-2aec6063a8da\tool-results\` (webfetch-*.pdf)
- this session's scratchpad (`dl_*` folders)
