# Antennas beyond dipoles, neutron/gamma shielding, and 3-D magnetostatics: source-checked benchmark data

Researched 2026-12-10 for the SolverStudio closeout. Three study areas:

- **Topic 1, antennas.** NEC-2 via PyNEC, Meep FDTD and openEMS. Covers the monopole over a perfect ground, the small loop, the 3-element Yagi, and NEC-2 ground cards.
- **Topic 2, radiation.** OpenMC and Geant4. Covers neutron slab transmission, point-isotropic gamma buildup, and the point-kernel formula.
- **Topic 3, magnetostatics on 3-D geometry with air.** GetDP 3-D and FEniCSx 3-D. Covers the sphere in a uniform field, TEAM problems 13, 20 and 7, and permanent-magnet closed forms.

## How to read this file

- **CONFIRMED:** read on a page or PDF opened in this session, and quoted word for word with its URL.
- **CONFIRMED (figure label):** a number printed on a drawing, read from a rendered page image.
- **DERIVED (my calc):** my own arithmetic. The formula and inputs are shown. It is not a source value.
- **INFERRED:** my reading of how a source's numbers fit together. It is not stated in the source.
- **NOT FOUND:** no public source opened in this session gave the value.
- **Typography.** Equations are transcribed from typeset or scanned PDFs: superscripts are written `^`, subscripts `_`, fraction bars `/`. Spelling, symbols and typos are kept as printed. "[sic]" marks typos that matter.
- **Table cells** that sit side by side in a source table are separated by " \| " inside quotes. Every row in a "source table" block below is a quote of the printed row.
- **Page references.** "p. N" is the page number printed on the page; "PDF p. N" is the page of the file.
- **How quotes were checked.** Every key table and equation was read from rendered page images of the PDFs, not only from extracted text. Several of the PDFs are scans with poor OCR; in those, decimal points are faint and were read from the image.
- **Rules followed.** Only public pages and freely available PDFs were used. No web archive, cache or user-agent change was used. No licensed standard or paywalled paper was downloaded; ANSI/ANS-6.4.3 itself was not downloaded. No downloaded file carried a licensee name. Sites that refused access are listed at the end.

---

## Topic 1: Antennas

### 1a. Quarter-wave monopole over a perfect (infinite PEC) ground plane

**Source 1: University of Toronto, ECE422 course notes, Prof. Sean Victor Hum.**
- "Image Theory / Monopoles", page 4: https://www.waves.utoronto.ca/prof/svhum/ece422/notes/14-monopole.pdf
- "Half-wave Dipole", page 5: https://www.waves.utoronto.ca/prof/svhum/ece422/notes/07-halfwave.pdf

**Source 2: N. K. Nikolova, McMaster University, "Lecture 9: Linear Wire Antennas – Dipoles and Monopoles" (2026 edition).** https://www.ece.mcmaster.ca/faculty/nikolova/antenna_dload/current_lectures/L09_Dipole.pdf. The dipole values are on PDF p. 12 and the monopole values on PDF pp. 23–24.

| Quantity | Value | Verbatim quote | Source | Status |
|---|---|---|---|---|
| λ/4 monopole input impedance | 36.5 + j21.25 Ω | "Z_monopole = 1/2 Z_dipole = 36.5 + j21.25 Ω (11)" and "or simply Z_monopole = 35 Ω at resonance." | UofT 14-monopole.pdf p. 4 | CONFIRMED |
| λ/4 monopole input impedance | 36.5 + j21.25 Ω | "The impedance of the λ/4-monopole is half that of the λ/2-dipole: Z_in^mp = 0.5Z_in^dp ≈ 0.5(73 + j42.5) = 36.5 + j21.25, Ω." | Nikolova L09 PDF p. 24 | CONFIRMED |
| Image-theory basis | Z_mono = ½ Z_dip | "The current distribution on a monopole is the same as that on the upper half of its dipole counterpart but the terminal voltage is only one-half that of the dipole. The input impedance of a monopole is therefore only half that of the respective dipole: Z_in^mp = 0.5Z_in^dp. (9.66)" | Nikolova L09 PDF p. 23 | CONFIRMED |
| λ/2 dipole input impedance | 73 + j42.5 Ω | "The final result for the dipole's input impedance is Z_dipole = 73 + j42.5 Ω. (21)" | UofT 07-halfwave.pdf p. 5 | CONFIRMED |
| λ/2 dipole radiation resistance | 73.1280 Ω | "R_rad = 2W_rad/I_m^2 = 73.1280 Ω (20)" | UofT 07-halfwave.pdf p. 5 | CONFIRMED |
| λ/2 dipole radiation resistance | 73.13 Ω | "R_r = R_r^in = 2Π/\|I_0\|^2 ≈ 73.13 Ω. (9.45)" | Nikolova L09 PDF p. 12 | CONFIRMED |
| λ/2 dipole at resonance (slightly shorter / lower f) | 70 + j0 Ω | "This occurs at a slightly lower frequency and produces Z_dipole = 70 + j0 Ω, (22)" | UofT 07-halfwave.pdf p. 5 | CONFIRMED |
| λ/4 monopole directivity | 3.28 (5.15 dBi) | "Example: A λ/4 monopole has a directivity of D = 2 × 1.64 = 3.28. In dB, it has 5.15 dBi of directivity (2.15 dBi + 3 dB)." | UofT 14-monopole.pdf p. 4 | CONFIRMED |
| λ/4 monopole directivity | 3.286 | "D_0^mp = 2D_0^dp ≈ 2·1.643 = 3.286." | Nikolova L09 PDF p. 24 | CONFIRMED |

**Conditions and caveats**
- 73 + j42.5 Ω is the classical value for an infinitely thin λ/2 dipole with a sinusoidal current. The λ/4 monopole value is half of that and needs an infinite, perfectly conducting ground.
- A finite wire radius changes both parts. The NEC-2 manual examples in 1d show this: a 0.001λ-radius λ/2 dipole gives 82.70 + j46.31 Ω with 7 segments.
- A solver benchmark should therefore test the image-theory ratio, Z_mono(h, a) = ½ Z_dip(2h, a) for the same wire radius a and segment length, rather than expect exactly 36.5 + j21.25 Ω from a thick wire.
- Nikolova prints D0 = 1.641 in Eq. (9.46) but uses 1.643 in the monopole bullet. That small inconsistency is in the source.

**DERIVED (my calc):** ½ × 73.13 Ω = 36.565 Ω. This is the same as the 36.5 Ω value, rounded.

### 1b. Small circular loop: radiation resistance

**Source 1: Nikolova, McMaster University, "LECTURE 12: Loop Antennas" (2026 edition).** https://www.ece.mcmaster.ca/faculty/nikolova/antenna_dload/current_lectures/L12_Loop.pdf

| Item | Verbatim quote | Where | Status |
|---|---|---|---|
| General form | "R_r = 2Π/I_0^2 = (1/6π) ηβ^4 A^2 = η (8/3) π^3 (A/λ^2)^2. (12.8)" | PDF p. 3 | CONFIRMED |
| Free-space constant | "In free space, η ≈ 120π Ω, and R_r ≈ 31171(A/λ^2)^2. (12.9)" | PDF p. 3 | CONFIRMED |
| N turns | "If the loop antenna has N turns, then the radiation resistance increases with a factor of N^2 (because the radiated power increases as I^2): R_r = η (8/3) π^3 (N A/λ^2)^2. (12.10)" | PDF p. 3 | CONFIRMED |
| Directivity | "The directivity is the same as that of an infinitesimal dipole: D_0 = 4π U_max/Π = 1.5. (12.11)" | PDF p. 3 | CONFIRMED |
| Validity | "Loop antennas are usually classified as electrically small (C < λ/3) and electrically large (C ~ λ). Here, C denotes the loop's circumference." | PDF p. 1 | CONFIRMED |
| Uniform-current general solution | "Π = (ωμ)^2/(4η) (I_0^2 A) ∫_0^π J_1^2(βa sinθ) sinθ dθ. (12.26)" and "R_r = 2Π/I_0^2 = (ωμ)^2/(2η) A ∫_0^π J_1^2(βa sinθ) sinθ dθ. (12.28)" | PDF p. 8 | CONFIRMED |
| Size statement | "The radiation resistance of small loops is very small. For example, for λ/100 < a < λ/30 the radiation resistance varies from ≈ 3×10^−3 Ω to ≈ 0.5 Ω." | PDF p. 8 | CONFIRMED (see the discrepancy note below) |

**Source 2: C. Lu, University of Kentucky, "EE522 NOTES (4)".** https://web.engr.uky.edu/~cclu/EE522/NTS522_d.pdf
- Quote: "Radiation resistance: R_r = 31200(S/λ^2)^2". Status: CONFIRMED.
- Quote: "If the number of turns is N, then the radiation resistance is R_r = 31200(NS/λ^2)^2". Status: CONFIRMED.
- This is the same formula with a rounded constant.

**DERIVED (my calc): the circumference form.** Start from Eq. (12.8) with η = 120π, β = 2π/λ, A = πa² and C = 2πa:

- R_r = (1/6π) η β^4 A^2 = 20 β^4 A^2 = 20 (2π/λ)^4 (πa^2)^2 = 20π^2 (2πa/λ)^4 = **20π^2 (C/λ)^4 Ω**.
- Equivalently, R_r = 320π^4 (A/λ^2)^2 Ω, and 320π^4 = **31170.9**. That matches the printed 31171.
- 20π^2 = 197.392.

No public page opened in this session prints "20π²(C/λ)⁴" literally; the form above is my algebra from Eq. (12.8).

**DERIVED (my calc): worked example for a benchmark.**
- "Small-loop" means 20π²(C/λ)⁴.
- "Uniform-current exact" means Eq. (12.28). With (ωμ)² = β²η² it becomes R_r = (π η (βa)²/2) ∫_0^π J_1²(βa sinθ) sinθ dθ. I evaluated it numerically with scipy.

| Loop radius a | C/λ | R_r small-loop (Ω) | R_r 31171(A/λ²)² (Ω) | R_r uniform-current exact (Ω) |
|---|---|---|---|---|
| λ/100 | 0.06283 | 0.003076 | 0.003076 | 0.003074 |
| C = 0.1λ (a = 0.015915λ) | 0.1000 | 0.019739 | 0.019739 | 0.019700 |
| λ/30 | 0.20944 | 0.37981 | 0.37981 | 0.37649 |
| λ/25 | 0.25133 | 0.78757 | 0.78757 | 0.77768 |
| λ/25, N = 8 turns (×N²) | 0.25133 | 50.40 | 50.40 | — |

**Notes**
- **Discrepancy in Nikolova's size statement.** Its own Eq. (12.28) gives about 0.38 Ω at a = λ/30, not "≈ 0.5 Ω" (my calc). The lower end, ≈ 3×10⁻³ Ω at λ/100, agrees. Do not use the 0.5 Ω figure as a benchmark.
- **For NEC or FDTD checks:** use a thin wire with b/a ≪ 1, and C ≲ λ/10 so that the uniform-current assumption holds. The loss resistance of a real wire is not included in R_r.
- **NOT FOUND:** a public page or PDF printing a numeric worked example such as "a = λ/25 → 0.788 Ω". The numbers in the table are my calculations.

### 1c. 3-element Yagi-Uda with published dimensions and gain

Three references were found. Two are 3-element designs, and one is a 5-element design that has a public NEC-2 run documented step by step.

#### 1c-A. NBS Technical Note 688, measured (P. P. Viezbicke, "Yagi Antenna Design", Dec. 1976)

- **PDF:** https://tf.nist.gov/general/pdf/451.pdf. This is a US Government publication. NIST catalogue: https://www.nist.gov/publications/yagi-antenna-design, DOI 10.6028/NBS.TN.688.
- **Table 1** is on p. 7 (PDF p. 14). Its caption reads: "TABLE 1. OPTIMIZED LENGTHS OF PARASITIC ELEMENTS FOR YAGI ANTENNAS OF SIX DIFFERENT LENGTHS".

**Source table, column "LENGTH OF YAGI IN WAVELENGTHS = 0.4".** This is the 3-element design: reflector, driven element and one director. Status: CONFIRMED.

| Row label (as printed) | 0.4λ column (as printed) |
|---|---|
| "LENGTH OF REFLECTOR, λ" | "0.482" |
| "LENGTH OF DIRECTOR, λ" – "1st" | "0.424" |
| "SPACING BETWEEN DIRECTORS, IN λ" | "0.20" |
| "GAIN RELATIVE TO HALF-WAVE DIPOLE IN dB" | "7.1" |
| "DESIGN CURVE (SEE FIG. 9)" | "(A)" |

The table footnote reads: "ELEMENT DIAMETER = 0.0085 \| f = 400 MHz \| REFLECTOR SPACED 0.2λ BEHIND DRIVEN ELEMENT".

**Conditions, quoted from the report.** All CONFIRMED.
- p. 1 (PDF p. 8): "All measurements were conducted at a modeling frequency of 400 MHz."
- p. 1: "The Yagi under test was mounted 3λ (wavelength) above ground and its gain was compared to a reference dipole antenna located approximately 5λ to one side and at the same height as the test antenna."
- p. 1: "The values of gain were reproducible to within 0.2 dB over the period when measurements were being carried out. The values presented are those measured in a forward direction compared to the maximum response of a dipole at the same height above ground and are believed accurate to within 0.5 dB. If referenced to an isotropic source, the values must be increased by 2.16 dB."
- p. 2 (PDF p. 9): "These tests as well as all others were carried out on a non-conducting plexiglass boom mounted 3λ above ground. With the exception of measurements stated in sections 3.3 and 3.4, all parasitic elements were constructed of 0.63 cm (one-fourth inch) diameter aluminum tubing. The driven element used in the Yagi as well as in the reference dipole was a half-wave folded dipole matched to 50 ohms using a double-stub tuner."
- p. 2: "The driven element consisted of a λ/2 folded dipole; the reflector was 0.482λ in length and spaced 0.2λ behind the driven element. The diameter of all elements was 0.0085λ (0.25 inches = 0.63cm)."
- p. 16 (PDF p. 23): "The beamwidth of the 3-element 0.4λ antenna, as shown in figure 14, measured 57° and 72° in the E and H planes respectively. The E plane, front-to-side ratio is in the order of 24 dB, while the radiation to the rear was only 8 dB down from that in the forward direction."
- p. 16: "...the 0.4, 0.8, 1.2, 2.2, 3.2 and 4.2λ long Yagis that yield gains of 7.1, 9.2, 10.2, 12.3, 13.4 and 14.2 dB respectively over that of a dipole mounted at the same height above ground."
- p. 16, from the 5-element worked example: "Element spacing = 0.2λ = 119 cm. (47 in.)" and "Overall length ≈ 0.8λ = 478 cm. (188 in.)"

**DERIVED and INFERRED for a model**
- **Layout (INFERRED).** The design example gives an overall length of 0.8λ for 5 elements at 0.2λ spacing, which is 4 gaps. So "length of Yagi" is measured from the reflector to the last director. The 0.4λ design is then: reflector at −0.2λ, driven element at 0, director at +0.2λ.
- **Gain (my calc).** 7.1 dBd + 2.16 = 9.26 dBi (2.16 dB is the report's own conversion).
- **Front-to-back (my reading of the quote).** About 8 dB measured.
- **Element diameter (my calc).** λ(400 MHz) = 0.74948 m, so 0.0085λ = 6.37 mm, consistent with 0.25 in = 6.35 mm.
- **Open parameter: driven element length.** The report gives none; it was "a half-wave folded dipole matched to 50 ohms". A NEC model must choose one, for example a resonant ≈0.47λ dipole. That choice mainly changes the impedance, not the forward gain.
- **Ground effect.** The gain is measured 3λ above real ground and relative to a dipole at the same height, so it is not a free-space directivity.
- **Boom.** The measurements used a non-conducting plexiglass boom (quoted above). The report's design procedure adds a separate length correction only when a metal boom is used (its Fig. 10, step 5 of the worked example). So the Table 1 lengths apply as they stand to a NEC model with no boom (INFERRED).

#### 1c-B. Stutzman & Thiele table, computed (3-element and 5-element rows)

- **Where found.** The table is reproduced in a public University of Utah homework handout: ECE 5324/6324, "HOMEWORK PROBLEMS 18-30", Spring 2013, PDF p. 5. https://my.ece.utah.edu/~ece5324/typed_hw3.pdf
- **Caption:** "Table 8.1 Characteristics of equally spaced Uda–Yagi antennas (Source: W. L. Stutzman and G. A. Thiele, (1981), Antenna Theory and Design, Wiley, New York. Reproduced by permission of John Wiley & Sons Inc.)"
- **Footnote:** "Conductor diameter = 0.005λ", "HP = half-power beamwidth", "SLL = Side-lobe level".
- **Column headings:** "Number of elements \| Spacing (wave lengths) \| Element lengths (wavelengths): Reflector \| Driver \| Director \| Gain (dB) \| Front-to-back ratio (dB) \| Input impedance (ohm) \| H-plane: HP_H (deg) \| SLL_H (dB) \| E-plane: HP_E (deg) \| SLL_E (dB)".

| Row (quoted) | Status |
|---|---|
| "3 \| 0.25 \| 0.479 \| 0.453 \| 0.451 \| 9.4 \| 5.6 \| 22.3 + j15.0 \| 84 \| −11.0 \| 66 \| −34.5" | CONFIRMED |
| "5 \| 0.15 \| 0.505 \| 0.476 \| 0.456 \| 10.0 \| 13.1 \| 9.6 + j13.0 \| 76 \| −8.9 \| 62 \| −23.2" | CONFIRMED |

- **Gain reference.** The table does not say whether "Gain (dB)" is dBi or dBd. Its size fits dBi: 9.4 dBd would be about 11.5 dBi, which is above what 3 elements can reach (INFERRED).
- **Not NEC.** These are computed values from the textbook, not measurements and not NEC-2 output.

#### 1c-C. Public NEC-2 run of the 5-element row (University of Utah ECE 5324 NEC lecture)

- **PDF:** "Numerical Electromagnetic Code (NEC) Lecture", https://www.ece.utah.edu/~ece5324/necode.pdf, slides on PDF pp. 30–34.
- **Software.** The run uses 4nec2 with the NEC-2 engine; the slide shows "Generate (F7) [Nec2dXS1k5]".
- **Status.** All values below were read from screenshot text on the slides. CONFIRMED (screenshot), unless marked otherwise.

| Item | Verbatim (slide text or screenshot) | Value |
|---|---|---|
| Design (slide 30) | "Five-element Yagi-Uda antenna design ◦ Spacing = 0.15λ ◦ Reflector length = 0.505 λ ◦ Driver length = 0.476 λ ◦ Three directors of length = 0.456 λ" | as in the 5-element table row |
| Targets to verify (slide 30) | "Gain = 10.0 dB ◦ Front-to-back ratio = 13.1 dB ◦ Input impedance = 9.6 + j13.0 ohms" | the table values |
| Geometry (slide 31) | "Geometry (Scaling=Wave- lenght" [sic]; wires 1–5 at X = 0.15, 0.3, 0.45, 0.6, 0.75; Z from "-0.505/2" to "0.505/2", "±0.476/2", "±0.456/2" (×3); "Segs 99"; "Radius 0.0025" | 99 segments per element; radius 0.0025λ (diameter 0.005λ) |
| Source (slide 32) | "Current-src", Tag "2", Seg "50" | centre of the driven element |
| Frequency (slide 33) | "Frequency 300 Mhz", "Wavelength 0.999 mtr" | — |
| NEC-2 impedance (slide 33) | "Impedance 9.03 + j 28.9" | **9.03 + j28.9 Ω**, against the table's 9.6 + j13.0 Ω |
| NEC-2 gain (slide 34) | "-23 < dBi < 9.31", "Max gain Phi:0", "Theta= 90" | **9.31 dBi**, against the table's 10.0 dB |
| Beamwidth and SLL (slide 34 annotations) | "HPBW ≈ 70°"; "Therefore, SLL ≈ -8.5 dB" | 70° against the table's 76°; −8.5 dB against the table's −8.9 dB |

- **Ground setting.** The slides do not show it. I assume the run is in free space (INFERRED).
- **Use.** This is the most directly usable PyNEC regression: same wire radius, same segmentation, current source in the centre segment. Expect about 9.31 dBi and 9.03 + j28.9 Ω, not the textbook table values.
- **NOT FOUND:** a public NEC-2 run of the 3-element row (9.4 dB, F/B 5.6 dB, 22.3 + j15.0 Ω), and any NEC model of the NBS TN 688 3-element design.

### 1d. NEC-2 / PyNEC documentation of ground planes

**GN card (NEC-2 User's Guide, Part III, HTML version).** https://www.nec2.org/part_3/cards/gn.html. All quotes CONFIRMED.
- "Purpose: To specify the relative dielectric constant and conductivity of ground in the vicinity of the antenna."
- "IPERF (I1) - Ground-type flag. The options are: -1 - nullifies ground parameters previously used and sets free-space condition. The remainder of the card is left blank in this case. O - finite ground, reflection coefficient approximation. 1 - perfectly conducting ground. 2 - finite ground, Sommerfeld/Norton method." The source prints the letter "O" for the digit zero [sic].
- "EPSE (F1) - Relative dielectric constant for ground in the vicinity of the antenna. Leave blank in case of a perfect ground." and "SIG (F2) - Conductivity in mhos/meter of the ground in the vicinity of the antenna. Leave blank in the case of a perfect ground."
- "a. For the case of an infinite ground plane, F3 through F6 are blank."
- "When a ground plane is specified, this fact should also be indicated on the GE card."

**GE card.** https://www.nec2.org/part_3/cards/ge.html. All quotes CONFIRMED; the typos are in the source.
- "1 - Indicates a ground plane is present. Structure symmetry is modified as required, and the current expansion is modified so that the currents an segments touching the ground (x, Y plane) are interpolated to their images below the ground (charge at base is zero)"
- "-1 - indicates a ground is present. Structure symmetry is modified as required. Current expansion, however, is not modified, Thus, currents on segments touching the ground will go to zero at the ground."
- "A positive or negative value of I1 does not cause a ground to be included in the calculation. It only modifies the geometry data as required when a ground is present."
- "When I1 is nonzero, no segment my extend below the ground plane (X,Y plane) or lie in this plane. Segments my end on the ground plane, however."
- "If the height of a horizontal wire is less than 10-3 times the segment length, I1 equal to 1 will connect the end of every segment in the wire to ground. I1 should be -1 to avoid this disaster."

**NEC-2 User's Guide, PDF.** https://www.nec2.org/other/nec2prt3.pdf. Section "3. Modeling Structures Over Ground" is on PDF pp. 13–14. All quotes CONFIRMED.
- "For a perfectly conducting ground, the code generates an image of the structure reflected in the ground surface. The image is exactly equivalent to a perfectly conducting ground and results in solution accuracy comparable to that for a free-space model. Structures may be close to the ground or contacting it in this case."
- "Wires may end on a ground plane with a condition that the charge density (i.e., derivative of current) be zero at the base of the wire, but this is accurate only for a perfectly conducting ground."
- PDF p. 82: "Over a perfectly conductive ground the average power gain should be 2. The computed result differs by about 1.5%, probably due to the 10-degree steps used in integrating the radiated power."

**NEC-2 documented example numbers.** Status: CONFIRMED from the rendered output pages.

| Example | Deck (quoted) | Result (quoted) | Use |
|---|---|---|---|
| Example 1, free space, PDF pp. 83–84 | "GW 0,7,0.,0.,-.25,0.,0.,.25,.001"; "EX 0 0 4 0 1."; output "FREQUENCY= 2.9980E+02 MHZ", "WAVELENGTH= 1.0000E+00 METERS" | Impedance "8.26979E+01 4.63060E+01" → **82.70 + j46.31 Ω** | λ/2 dipole, radius 0.001λ, 7 segments: a finite-radius reference |
| Example 3, perfect ground, PDF pp. 92–94 | "GW 0 9 0. 0. 2. 0. 0. 7. .3"; "GE 1"; "EK"; "FR 0 1 0 0 30."; "EX 0 0 5 0 1."; "GN 1"; output "ANTENNA ENVIRONMENT - - - PERFECT GROUND" | Impedance "1.06437E+02 9.90578E+00" → **106.44 + j9.91 Ω**; "AVERAGE POWER GAIN= 2.02793E+00"; maximum vertical gain "8.52" dB at θ = 90° | vertical 5 m wire, radius 0.3 m, 30 MHz, base 2 m above perfect ground, extended thin-wire kernel. Average gain should be 2. |

**PyNEC and nec2++.**
- The PyNEC README on PyPI (https://pypi.org/project/PyNEC/, version 2.4.1, read through the PyPI JSON API) shows free space set by `context.gn_card(-1, 0, 0, 0, 0, 0, 0, 0)` after `context.geometry_complete(0)`. CONFIRMED.
- Repository helper https://raw.githubusercontent.com/tmolteno/python-necpp/master/PyNEC/example/context_clean.py. CONFIRMED.
  - `def set_perfect_ground(self): gn_perfectly_conducting = 1 ... self.context.gn_card(gn_perfectly_conducting, no_ground_screen, 0, 0, 0, 0, 0, 0)`
  - `geometry_complete(...)` maps `ground_plane_current_expansion = 1` and `ground_plane_no_current_expansion = -1` to `self.context.geometry_complete(...)`.
- nec2++ header https://raw.githubusercontent.com/tmolteno/necpp/master/src/nec_context.h. CONFIRMED.
  - "\param ground_type (was IPERF) Ground-type flag. The options are: ... \arg \c 1 - Perfectly conducting ground."
  - For `geometry_complete(int gpflag)`: "Native GE ground flag: 0 = no ground, 1 = image interpolation (charge zero at base), -1 = zero current at the ground plane."

**Recipe for the app's monopole-over-PEC check (INFERRED from the documentation above).**
1. Put a vertical wire from z = 0 to z = h.
2. Call `geometry_complete(1)` (GE 1), so the base current is interpolated to its image.
3. Call `gn_card(1, 0, 0, 0, 0, 0, 0, 0)` (GN 1, perfect ground).
4. Place the source on the base segment.
5. Compare with a free-space dipole of length 2h with the same radius and segment length: Z_mono should be about Z_dip/2.
6. Check the average power gain: it should be 2 (1.5 % in the manual's own example).

---

## Topic 2: Radiation (OpenMC, Geant4)

### 2a. Neutron transmission through a slab (uncollided) and removal cross sections

**Formula source: M. Grotenhuis, "Lecture Notes on Reactor Shielding", ANL-6000 (Argonne National Laboratory, March 1959).** This is a US AEC public report, hosted by the UNT Digital Library: https://digital.library.unt.edu/ark:/67531/metadc1021062/m2/1/high_res_d/4256558.pdf. The following is on p. 59 (PDF p. 61). CONFIRMED.
- "It is usually practical to assume exponential attenuation for both fast neutrons and gamma rays, and, if a total cross section is used, the resulting flux is the uncollided flux."
- "In the simple point-source geometry, the uncollided flux is Φ(R) = Q_0 e^-σR/4πR^2 part/cm^2 sec . 3.26"
- "Throughout this discussion σ denotes the total macroscopic particle cross section for the shield material."

For a normally incident beam on a slab, the uncollided transmission is therefore T = exp(−Σ_t x). The same exponential along the ray, for a point source behind a slab, is written in the BYU slides quoted in 2c.

**Total cross sections at 14 MeV.** These come from JENDL-5 per-nuclide tables published by the JAEA Nuclear Data Center. URL pattern: https://wwwndc.jaea.go.jp/jendl/j5/elm/Table/zZZZ/TA.html, for example `z001/T1.html` for H-1.
- Column headings, as printed: "MT \| Reaction \| 0.0253-eV \| Maxwellian Average \| g-factor \| Resonance Integral \| 14-MeV \| Fis. Spec. Average".
- Footnote on every page: "These cross sections are calculated from JENDL-5 at 300K using with LINEAR, RECENT and SIGMA1 codes of PREPRO."
- The calculation page (https://wwwndc.jaea.go.jp/jendl/j5/elm/calc.html) defines the fission-spectrum average as a "U-235 Thermal Fission-Neutron Spectrum Average" with "The parameters a and b are 0.988 MeV and 2.249 MeV−1, respectively. The fission spectrum is based on Watt's formula". It does not define the "14-MeV" column further. I read it as the pointwise value at 14.0 MeV (INFERRED).

| Nuclide (page) | Quoted "(n,total)" row | σ_t at 14 MeV | Status |
|---|---|---|---|
| H-1 (z001/T1) | "1 \| (n,total) \| 30.63 (b) \| 33.18 (b) \| 1.083 \| − \| 687.6 (mb) \| 3.927 (b)" | 0.6876 b | CONFIRMED |
| H-2 (z001/T2) | "1 \| (n,total) \| 4.247 (b) \| 4.706 (b) \| 1.108 \| − \| 802.3 (mb) \| 2.538 (b)" | 0.8023 b | CONFIRMED |
| C-12 (z006/T12) | "1 \| (n,total) \| 4.954 (b) \| 5.590 (b) \| 1.128 \| − \| 1.304 (b) \| 2.350 (b)" | 1.304 b | CONFIRMED |
| C-13 (z006/T13) | "1 \| (n,total) \| 5.559 (b) \| 6.273 (b) \| 1.128 \| − \| 1.474 (b) \| 2.310 (b)" | 1.474 b | CONFIRMED |
| O-16 (z008/T16) | "1 \| (n,total) \| 3.987 (b) \| 4.499 (b) \| 1.129 \| − \| 1.611 (b) \| 2.772 (b)" | 1.611 b | CONFIRMED |
| O-17 (z008/T17) | "1 \| (n,total) \| 3.861 (b) \| 4.327 (b) \| 1.121 \| − \| 1.563 (b) \| 2.536 (b)" | 1.563 b | CONFIRMED |
| O-18 (z008/T18) | "1 \| (n,total) \| 3.532 (b) \| 3.987 (b) \| 1.129 \| − \| 1.589 (b) \| 3.656 (b)" | 1.589 b | CONFIRMED |
| Fe-54 (z026/T54) | "1 \| (n,total) \| 4.436 (b) \| 4.720 (b) \| 1.064 \| − \| 2.538 (b) \| 3.698 (b)" | 2.538 b | CONFIRMED |
| Fe-56 (z026/T56) | "1 \| (n,total) \| 14.79 (b) \| 16.36 (b) \| 1.106 \| − \| 2.610 (b) \| 3.248 (b)" | 2.610 b | CONFIRMED |
| Fe-57 (z026/T57) | "1 \| (n,total) \| 3.091 (b) \| 3.171 (b) \| 1.026 \| − \| 2.644 (b) \| 4.136 (b)" | 2.644 b | CONFIRMED |
| Fe-58 (z026/T58) | "1 \| (n,total) \| 8.857 (b) \| 9.831 (b) \| 1.110 \| − \| 2.680 (b) \| 4.168 (b)" | 2.680 b | CONFIRMED |
| Pb-204 (z082/T204) | "1 \| (n,total) \| 12.94 (b) \| 14.52 (b) \| 1.122 \| − \| 5.285 (b) \| 6.218 (b)" | 5.285 b | CONFIRMED |
| Pb-206 (z082/T206) | "1 \| (n,total) \| 10.88 (b) \| 12.28 (b) \| 1.129 \| − \| 5.244 (b) \| 6.190 (b)" | 5.244 b | CONFIRMED |
| Pb-207 (z082/T207) | "1 \| (n,total) \| 11.43 (b) \| 12.82 (b) \| 1.122 \| − \| 5.322 (b) \| 6.453 (b)" | 5.322 b | CONFIRMED |
| Pb-208 (z082/T208) | "1 \| (n,total) \| 11.46 (b) \| 12.94 (b) \| 1.129 \| − \| 5.310 (b) \| 6.390 (b)" | 5.310 b | CONFIRMED |

**Isotopic abundances.** From the NIST "Atomic Weights and Isotopic Compositions" pages, https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=Fe (and ele=Pb, C, O, H). CONFIRMED.
- Fe: "Mass Number = 54 Isotopic Composition = 0.05845(35)"; 56 = "0.91754(36)"; 57 = "0.02119(10)"; 58 = "0.00282(4)". "Standard Atomic Weight = 55.845(2)".
- Pb: 204 = "0.014(1)"; 206 = "0.241(1)"; 207 = "0.221(1)"; 208 = "0.524(1)". "Standard Atomic Weight = 207.2(1)".
- C: 12 = "0.9893(8)"; 13 = "0.0107(8)".
- O: 16 = "0.99757(16)"; 17 = "0.00038(1)"; 18 = "0.00205(14)".
- H: 1 = "0.999885(70)"; 2 = "0.000115(70)".

**Densities.** From NIST X-Ray Mass Attenuation Coefficients (Hubbell & Seltzer), Tables 1 and 2: https://physics.nist.gov/PhysRefData/XrayMassCoef/tab1.html and https://physics.nist.gov/PhysRefData/XrayMassCoef/tab2.html. CONFIRMED.
- Iron "7.874E+00" g/cm³. Lead "1.135E+01".
- "Water, Liquid" "1.000E+00". "Polyethylene" "9.300E-01". "Concrete, Ordinary" "2.300E+00".
- NIST notes: "Some density values are only nominal".

**DERIVED (my calc): Σ_t at 14 MeV and uncollided transmission T = exp(−Σ_t x).**
- Formulas: N = ρ N_A / M with N_A = 6.02214076e23; σ(natural) = Σ abundance × σ_isotope; Σ_t = N σ × 10⁻²⁴.
- Natural-element σ_t (my calc): H 0.68761 b; O 1.61094 b; C 1.30582 b; Fe 2.60671 b; Pb 5.29640 b.

| Material (density) | Molecules or atoms per cm³ | σ per formula unit | Σ_t (cm⁻¹) | Mean free path (cm) | T at the listed thicknesses |
|---|---|---|---|---|---|
| Water H₂O (1.000 g/cm³, M = 18.015) | 3.3429e22 | 2σ_H + σ_O = 2.98616 b | **0.09982** | 10.02 | 10 cm: 0.3685; 20 cm: 0.1358; 30 cm: 0.05005 |
| Polyethylene (CH₂)n (0.930 g/cm³, M = 14.027) | 3.9927e22 | σ_C + 2σ_H = 2.68105 b | **0.10705** | 9.34 | 10 cm: 0.3429; 20 cm: 0.1176; 30 cm: 0.0403 |
| Iron (7.874 g/cm³, M = 55.845) | 8.4911e22 | 2.60671 b | **0.22134** | 4.52 | 5 cm: 0.3307; 10 cm: 0.1093; 20 cm: 0.01195 |
| Lead (11.35 g/cm³, M = 207.2) | 3.2988e22 | 5.29640 b | **0.17472** | 5.72 | 5 cm: 0.4175; 10 cm: 0.1743; 20 cm: 0.03037 |

**Caveats for the table above**
- OpenMC and Geant4 do not use JENDL-5 by default. OpenMC commonly ships ENDF/B data, and Geant4's G4NDL is ENDF/B-based. The exact check is exp(−Σ_t x), with Σ_t taken from the library the app actually loads. The JENDL-5 numbers are an independent cross-check; library-to-library differences were not checked in this session.
- Iron and lead with only Fe-56 or Pb-208 would give Σ_t = 0.22162 and 0.17517 cm⁻¹, within 0.3 % of the natural values.
- D–T neutrons are about 14.1 MeV. The JENDL column is at 14 MeV; the difference was not checked.
- Fission-spectrum-averaged σ_t (last column of the JENDL rows) must not be put into exp(−Σx) for a fission spectrum, because ⟨e^(−σx)⟩ ≠ e^(−⟨σ⟩x). Those values are only good as a thin-slab check.

**Removal cross sections (fission neutrons).** From ANL-6000, Section 4. CONFIRMED.
- Definition, p. 89 (PDF p. 91): "If this experiment is repeated for a range of slab thicknesses and positions, and if it is found that the attenuation caused by the slab of material #2 can be described by an exponential function of a constant of proportionality times its thickness, this constant is then defined to be the removal cross section of material #2 with respect to material #1."
- Measurement condition, p. 90 (PDF p. 92): "Thus, most removal cross sections have been measured in the Lid Tank Facility^23 at Oak Ridge, which consists of a large tank of water containing a 28-inch diameter disc source of fission neutrons. Hence, the values^24 so obtained are removal cross sections with respect to water as the principal neutron attenuating substance (see Tables 4.2, 4.3 and Figure 4.2)."

**Source table: ANL-6000 Table 4.2, "REMOVAL AND TOTAL (at 8 Mev) CROSS SECTIONS FOR VARIOUS ELEMENTS".** Printed p. 90 (PDF p. 92); the table cites "Chapman, G T, and C L Storrs, ... AECD-3978 (ORNL-1843)(September 19, 1955)". The scan drops most decimal points, so the cells below are quoted as they appear. The decimal values used in the calculations (for example 1.98 ± 0.08 b for iron) follow from the column alignment. They also check against the products printed in the next column, for example 1.08×10⁻² × 1.98 = 2.14×10⁻² cm²/g for iron (my check).

| Element | σ_R (barns) | Σ_R/ρ (cm²/g) | σ_T at 8 MeV (barns) | Σ_T/ρ at 8 MeV (cm²/g) | Status |
|---|---|---|---|---|---|
| "Hydrogen^a" | "1 00 ± 0 05" | "(5 98 ± 0 3) x 10^-1" | "1 10" | "6 58 x 10^-1" | CONFIRMED |
| "Carbon" | "0 81 ± 0 05" | "(4 07 ± 0 24) x 10^-2" | "1 60" | "8 03 x 10^-2" | CONFIRMED |
| "Oxygen^a" | "0 99 ± 0 10" | "(3 72 ± 0 37) x 10^-2" | "1 20" | "4 51 x 10^-2" | CONFIRMED |
| "Iron" | "1 98 ± 0 08" | "(2 14 ± 0 09) x 10^-2" | "3 20" | "3 46 x 10^-2" | CONFIRMED |
| "Lead" | "3 53 ± 0 30" | "(1 03 ± 0 09) x 10^-2" | "5 20" | "1 51 x 10^-2" | CONFIRMED |

The footnote reads: "^aDerived σ_R values from measurements behind compounds of the elements".

**Other removal data in ANL-6000.**
- Table 4.3 ("REMOVAL CROSS SECTIONS FOR VARIOUS COMPOUNDS", p. 91, PDF p. 93) gives "Oil, CH_2 \| 2 84 0 11". That is 2.84 ± 0.11 b per CH₂; the ± sign is missing in the scan. CONFIRMED.
- Table 4.5 ("MEASURED RELAXATION LENGTHS FOR SEVERAL CONCRETES AS A FUNCTION OF CONCRETE TEMPERATURE (Sulfur Foil Activation Method)", PDF p. 99) gives "Ordinary \| 2.47 \| 11.8*", with the footnote "*11.8 cm for first 2 ft; 12.4 cm for next 2 ft". CONFIRMED.

**DERIVED (my calc): Σ_R.**

| Material | Formula | Σ_R (cm⁻¹) |
|---|---|---|
| Water (ρ = 1.000) | mass fractions H 0.11191, O 0.88809: 0.11191 × 0.598 + 0.88809 × 0.0372 | **0.1000** |
| Iron | 7.874 × 0.0214 | **0.1685** |
| Lead | 11.35 × 0.0103 | **0.1169** |
| Polyethylene (ρ = 0.930) | 3.9927e22 × 2.84e-24 | **0.1134** |
| Ordinary concrete (ρ = 2.47) | 1/relaxation length = 1/11.8 | **0.0847** (0.0806 for the next 2 ft) |

**Notes on removal cross sections**
- The often-quoted water value of 0.103 cm⁻¹ was not found in a source opened in this session.
- Removal cross sections describe fission-neutron dose attenuation in a hydrogenous medium. They are not the uncollided Σ_t, so a Monte Carlo check must tally the same quantity, for example the fast-neutron dose behind a slab placed in water.

### 2b. Point-isotropic source in an infinite medium: gamma buildup factors (public NRC/ORNL report)

**Source: D. K. Trubey, "New Gamma-Ray Buildup Factor Data for Point Kernel Calculations: ANS-6.4.3 Standard Reference Data", NUREG/CR-5740, ORNL/RSIC-49/R1 (August 1991).**
- This is a US NRC/ORNL report, public on OSTI. Record: https://www.osti.gov/biblio/5441669. PDF: https://www.osti.gov/servlets/purl/5441669.
- It is not the licensed ANSI standard. It carries no licensee marking (checked).

**Definitions and conditions.** CONFIRMED. The definitions are on p. II-1 (PDF p. 29); the infinite-medium and coherent-scattering statements are on p. II-4 (PDF p. 32).
- "Buildup factor. In the passage of radiation through a medium, the ratio of the total value of a specified radiation quantity at any point to the contribution to that value from radiation reaching the point without having undergone a collision."
- p. II-1: "Buildup factor, exposure, B_D. A photon buildup factor in which the quantity of interest is exposure. The energy response function is that of absorption in air."
- p. II-4, §3.6: "The buildup factors presented in the tables are for an infinite medium of shielding material, and must be corrected, if more realistic dose values are to be obtained for radiation protection purposes."
- p. II-4, §4.1: "Coherent scattering was neglected in computing the buildup factor for the data presented in this standard, and therefore the attenuation coefficient (without coherent) should be used to determine the number of mean free paths at the source energy. It should be recognized that neglecting coherent scattering and assuming free-electron Compton scattering can result in an error in the buildup factor of more that [sic] 20% for energies below about 20 keV and shield thicknesses near 10 mfp." The 1 MeV values used here are far above that 20 keV limit.

**Source table: Table 3, "Exposure Buildup Factors", 1 MeV column.** R is the distance from the point isotropic source in mean free paths. Pages: water p. II-42 (PDF p. 70), iron p. II-33 (PDF p. 61), lead p. II-40 (PDF p. 68). All values CONFIRMED.

| R (mfp) | Water, 1 MeV | Iron, 1 MeV | Lead, 1 MeV |
|---|---|---|---|
| 0.5 | 1.47 | 1.41 | 1.20 |
| 1.0 | 2.08 | 1.85 | 1.38 |
| 2.0 | 3.62 | 2.85 | 1.68 |
| 3.0 | 5.50 | 4.00 | 1.95 |
| 4.0 | 7.68 | 5.30 | 2.19 |
| 5.0 | 1.01E1 | 6.74 | 2.43 |
| 6.0 | 1.28E1 | 8.31 | 2.66 |
| 7.0 | 1.58E1 | 1.00E1 | 2.89 |
| 8.0 | 1.90E1 | 1.18E1 | 3.10 |
| 10.0 | 2.61E1 | 1.58E1 | 3.51 |
| 15.0 | 4.77E1 | 2.75E1 | 4.45 |
| 20.0 | 7.40E1 | 4.13E1 | 5.27 |
| 25.0 | 1.04E2 | 5.70E1 | 5.98 |
| 30.0 | 1.39E2 | 7.45E1 | 6.64 |
| 35.0 | 1.77E2 | 9.35E1 | 7.23 |
| 40.0 | 2.18E2 | 1.14E2 | 7.79 |

The tables also cover 0.015–15 MeV, and other materials including concrete and air.

**Attenuation coefficients to convert mfp to cm.** NUREG/CR-5740 Table 1a, "Photon Mass Attenuation Coefficients (cm^2/g) (without coherent scattering)", at "1.000" MeV. CONFIRMED.
- Water "7.062E−02" (p. II-11, PDF p. 39).
- 26Fe "5.957E−02" (PDF p. 38).
- 82Pb "6.844E−02" (p. II-11, PDF p. 39).

For comparison, NIST with coherent scattering, at "1.00000E+00" MeV (CONFIRMED):
- Water: "7.072E-02" μ/ρ and "3.103E-02" μ_en/ρ (https://physics.nist.gov/PhysRefData/XrayMassCoef/ComTab/water.html).
- Iron: "5.995E-02" (…/ElemTab/z26.html).
- Lead: "7.102E-02" (…/ElemTab/z82.html).
- For lead at 1 MeV the two sets differ by 3.8 % (my calc). Use the without-coherent value when applying these buildup factors.

**Second public set: Goldstein & Wilkins (1954) dose buildup.** ANL-6000 Table 5.6, "DOSE BUILD-UP FACTOR FOR A POINT ISOTROPIC SOURCE", p. 127 (PDF p. 129). It is "From H. Goldstein and J. E. Wilkins, Jr., 'Calculations of the Penetrations of Gamma-Rays - Final Report,' NYO-3075 (June 30, 1954)". 1 MeV column, CONFIRMED:

| μx | Water | Iron | Lead |
|---|---|---|---|
| 1 | 2.13 | 1.87 | 1.37 |
| 2 | 3.71 | 2.89 | 1.69 |
| 4 | 7.68 | 5.39 | 2.26 |
| 7 | 16.2 | 10.2 | 3.02 |
| 10 | 27.1 | 16.2 | 3.74 |
| 15 | 50.4 | 28.3 | 4.81 |
| 20 | 82.2 | 42.7 | 5.86 |

The 1954 dose buildup and the 1991 exposure buildup agree within about 4 % for water and iron up to 10 mfp (my calc). The difference grows to about 11 % at 20 mfp for both water (82.2 vs 74.0) and lead (5.86 vs 5.27). This spread is a realistic tolerance for a Monte Carlo comparison.

**DERIVED (my calc): benchmark for a 1 MeV point isotropic source in an infinite medium.**
- Formulas: μ = (μ/ρ without coherent) × ρ; r = n/μ; φ_unc/S = e^(−n)/(4π r²) per cm² per source photon. The buildup-corrected exposure-weighted flux is B_D·φ_unc, where B_D is the source's symbol for the exposure buildup factor.
- Water: μ = 0.07062 cm⁻¹, mfp 14.16 cm. Iron: μ = 0.46905 cm⁻¹, mfp 2.132 cm. Lead: μ = 0.77679 cm⁻¹, mfp 1.287 cm.

| Medium | n = μr | r (cm) | φ_unc/S (cm⁻²) | B_D (NUREG) | B_D·φ_unc/S |
|---|---|---|---|---|---|
| Water | 1 | 14.160 | 1.4600e-4 | 2.08 | 3.037e-4 |
| Water | 4 | 56.641 | 4.5430e-7 | 7.68 | 3.489e-6 |
| Water | 10 | 141.603 | 1.8018e-10 | 26.1 | 4.703e-9 |
| Iron | 1 | 2.132 | 6.4408e-3 | 1.85 | 1.192e-2 |
| Iron | 4 | 8.528 | 2.0042e-5 | 5.30 | 1.062e-4 |
| Iron | 10 | 21.319 | 7.9486e-9 | 15.8 | 1.256e-7 |
| Lead | 1 | 1.287 | 1.7665e-2 | 1.38 | 2.438e-2 |
| Lead | 4 | 5.149 | 5.4967e-5 | 2.19 | 1.204e-4 |
| Lead | 10 | 12.873 | 2.1800e-8 | 3.51 | 7.652e-8 |

**How to compare a Monte Carlo run**
- Tally the uncollided flux (for example OpenMC's collision-count filter with bin 0, or a Geant4 first-interaction flag) and the total flux on a spherical shell at r.
- Weight both by an air-kerma or exposure response; the source defines exposure as "absorption in air".
- Turn coherent (Rayleigh) scattering off, or account for it.
- The ratio of the two tallies is B_D.

**Multi-layer slabs.**
- **Uncollided (exact).** The BYU slides quoted in 2c give φ⁰ = (S_p/4πr²) exp(−Σμ_i t_i).
- **Approximate multi-layer buildup rules.** These are in ANL-6000; Eqs. 5.20–5.22 are on p. 129 (PDF p. 131). CONFIRMED.
  - p. 19 (PDF p. 21): "No universal method for computing buildup through multi-layer shields exists, although some progress is being made in this direction."
  - "In a case where the shield is predominantly one material, the use of the equation B(μx) = B_1 (μ_1x_1) + B_2 (μ_2x_2) 5.20 is a reasonable assumption."
  - "if material 1 is lead and material 2 is water, and the gamma-ray energy is below 3 Mev, the total build-up may be represented as B(μx) = B_1(μ_1x_1) x B_2(μ_2x_2) . 5.21"
  - "In case water is the first layer, the degraded photons are easily removed by the lead in the second layer and the build-up is substantially reduced. In this case it may be represented as B(μx) = B_2(μ_1x_1 + μ_2x_2) . 5.22"
- **Ambiguity.** In Eq. 5.22 the material numbering is ambiguous as printed. My reading is that the buildup of the outer layer is evaluated at the total mfp (INFERRED).
- **NOT FOUND:** a public multi-layer slab benchmark with published flux or dose values. These rules are approximations, not a reference solution.

### 2c. Point-isotropic uncollided flux formula

| Source | Verbatim quote | Status |
|---|---|---|
| ANL-6000, p. 59 (PDF p. 61), https://digital.library.unt.edu/ark:/67531/metadc1021062/m2/1/high_res_d/4256558.pdf | "In the simple point-source geometry, the uncollided flux is Φ(R) = Q_0 e^-σR/4πR^2 part/cm^2 sec . 3.26 Throughout this discussion σ denotes the total macroscopic particle cross section for the shield material. The function e^-σR/4πR^2 is sometimes referred to as the point kernel." | CONFIRMED |
| ANL-6000, p. 128 (PDF p. 130), with buildup | "Φ(r) = ∫_A dA Q_2 e^-μR/4πR^2 B(μR) . 5.19" | CONFIRMED |
| BYU Ch. E 412 "Introductory Nuclear Engineering", Lecture 12 "Radiation/Matter Interactions II", slides 12–13, https://www.et.byu.edu/~mjm82/che412/Winter2018/LectureNotes/Lecture_12_notes.pdf | Slide "Uncollided Flux – Through homogeneous medium": "φ^0(r) = S_p/(4πr^2) exp(−μr)". Slide "Through homogeneous slab": "φ^0(r) = S_p/(4πr^2) exp(−μt)" and "R^0(r) = ΔV_d μ_d S_p/(4πr^2) exp(−Σ_i μ_i t_i)" | CONFIRMED |

In these formulas μ (or σ) is the total linear attenuation coefficient for photons, or Σ_t for neutrons. The source is isotropic and emits S (or Q_0) particles per second; the result is particles per cm² per second.

---

## Topic 3: Magnetostatics on 3-D geometry with air

### 3a. Linear magnetisable sphere in a uniform applied field

**Source 1: R. Fitzpatrick (University of Texas at Austin), "Soft Iron Sphere in Uniform Magnetic Field".** Online lecture notes: https://farside.ph.utexas.edu/teaching/jk1/lectures/node62.html. CONFIRMED (read from the LaTeX alt text of the equations).
- "Consider a sphere of soft iron placed in an initially uniform external field B_0 = B_0 e_z."
- "μ_0 H = B_0 − (1/3) μ_0 M, (737)" and "B = B_0 + (2/3) μ_0 M. (738)"
- "μ_0 M = 3((μ−μ_0)/(μ+2 μ_0)) B_0, (739)"
- "with B = (3 μ/(μ+2 μ_0)) B_0, (740)"
- "Clearly, for a highly permeable material (i.e., μ/μ_0 ≫ 1, which is certainly the case for soft iron) the magnetic field strength inside the sphere is approximately three times that of the externally applied field."

With μ = μ_r μ_0, Eq. (740) is B_in = 3μ_r/(μ_r + 2) · B_0.

**Source 2: University of Rochester PHY 415, "Unit 3-4-S: An Example" (Gaussian units, μ dimensionless).** https://www.pas.rochester.edu/~stte/phy415F21/units/unit_3-4-supp.pdf, pp. 1–2. CONFIRMED.
- "Suppose we have a sphere of magnetizable material of radius R and permeability µ. The sphere is in an external magnetic field B_0 = B_0 ẑ."
- "H^in = −∇φ_M^in = 3B_0/(2+µ) ẑ is uniform inside the sphere (3.4.S.15)"
- "B^in = µH^in = 3µB_0/(2+µ) ẑ"

**DERIVED (my calc), from Eq. (740) and (739)**

| μ_r | B_in/B_0 = 3μ_r/(μ_r+2) | H_in/H_0 = 3/(μ_r+2) | μ_0 M/B_0 = 3(μ_r−1)/(μ_r+2) |
|---|---|---|---|
| 1 | 1.000000 | 1.000000 | 0 |
| 2 | 1.500000 | 0.750000 | 0.750000 |
| 10 | 2.500000 | 0.250000 | 2.250000 |
| 100 | 2.941176 | 0.029412 | 2.911765 |
| 1000 | 2.994012 | 0.002994 | 2.991018 |

**Field outside the sphere.** It is B_0 plus a dipole of moment m = (4/3)πa³M, with M taken from Eq. (739). The dipole form comes from Fitzpatrick's uniformly-magnetised-sphere page (see 3c), and the superposition is the method stated in node62. This makes it a good 3-D check on a mesh truncated in air.

### 3b. TEAM Workshop problems (public problem PDFs on compumag.org)

The problem list is at https://www.compumag.org/wp/team/.

#### TEAM 13: 3-D non-linear magnetostatic model (steel plate between two steel channels, rectangular coil)

PDF: https://www.compumag.org/wp/wp-content/uploads/2018/06/problem13.pdf

**Problem statement (p. 1).** CONFIRMED.
- "An exciting coil is set between two steel channels, and a steel plate is inserted between the channels. The coil is excited by dc current. The ampere turns are 1000 and 3000 AT which is sufficient to saturate the steel."
- "The B-H curve of the steel shown in Fig.3 is to be used." "The curve for high flux densities (B>1.8T) should be approximated by Eq.(1): B=µ0H + (aH^2 + bH + c) (1.8≤B≤2.22T) ... B=µ0H + Ms (B≥2.22T) ... The constants a, b and c are −2.381x10^−10, 2.327x10^−5, and 1.590 respectively. Ms is the saturation magnetization (2.16T) of the steel."

**Geometry: Fig. 1 labels, "unit : mm", PDF p. 3.** CONFIRMED (figure label).
- Channels: 3.2 mm thick, 120 mm long, outer height 126.4 mm, flange width 50 mm.
- Central plate: 3.2 mm thick. Gap labelled 0.5 mm on each side; 4.2 mm between channels.
- Coil: "coil (dc 1000 and 3000 AT)". 100 mm high, 25 mm wide. Inner straight side 150 mm, corner radii "R25" (inner) and "R50" (outer).
- Placement: the two channels sit on opposite sides of the plate, with their centre lines 40 mm from the x axis (y = ±40 mm). The plate is centred on y = 0, as the table coordinates below confirm.

**Coordinates from the measured-results table (PDF p. 13).** CONFIRMED.
- Plate: "0.0≤x≤1.6", "−25.0≤y≤25.0".
- Channel top: "15.0≤y≤65.0", "60.0≤z≤63.2".
- Channel side: "122.1≤x≤125.3".

**DERIVED (my calc).** The coil cross-section is 25 × 100 mm = 2500 mm², so J = 0.4 A/mm² at 1000 AT and 1.2 A/mm² at 3000 AT. The NGSolve TEAM-13 example uses `A = 2500*1e-6` and `J0 = I0N/A`.

**B-H data, Fig. 3 (PDF p. 5): 27 points.** Pairs B (T) / H (A/m), CONFIRMED.
- 0/0, 0.0025/16, 0.0050/30, 0.0125/54, 0.025/93, 0.05/143
- 0.10/191, 0.20/210, 0.30/222, 0.40/233, 0.50/247, 0.60/258, 0.70/272, 0.80/289, 0.90/313
- 1.00/342, 1.10/377, 1.20/433, 1.30/509, 1.40/648, 1.50/933
- 1.55/1228, 1.60/1934, 1.65/2913, 1.70/4993, 1.75/7189, 1.80/9423

**Two different B-H data sets in the same official PDF**
- PDF pp. 14–15 give a second "B-H curve of steel" with "a : −2.822×10^-10", "b : 2.529×10^-5", "c : 1.591", "Ms : saturation magnetization (2.16T)". They also give a 24-point "Typewritten data for the B-H curve": 0/0, 0.025/45, 0.05/75, 0.10/120, 0.20/173, 0.30/201, 0.40/222, 0.50/240, 0.60/250, 0.70/265, 0.80/280, 0.90/300, 1.00/330, 1.10/365, 1.20/415, 1.30/500, 1.40/640, 1.50/890, 1.55/1150, 1.60/1940, 1.65/3100, 1.70/4370, 1.75/6347, 1.80/8655.
- The problem text (p. 1) refers to Fig. 3 and to the first set of constants. The NGSolve example uses the 27-point Fig. 3 data.
- Each fit joins its own table at 1.8 T (my calc): the first gives 1.7999 T at H = 9423 A/m; the second gives 1.7996 T at H = 8655 A/m.
- Recommendation: use the Fig. 3 data and the constants −2.381e-10, 2.327e-5 and 1.590, and state which set was used.

**Measured average |B| in the steel, 1000 AT ("Average flux density |B| in steel plate (1OOOAT, measured)", PDF p. 13).**
- The two columns are "G=0.52(mm)" and "G=0.47(mm)". G is not defined on the page. I read it as the actual plate–channel gap of two test builds, since the drawing gives 0.5 mm (INFERRED).
- The "NGSolve sim" column is computed, not measured. It comes from https://ngsolve.github.io/TEAM-problems/TEAM-13/solution_of_team13_problem.html (TU Wien, order 2 H(curl), 27-point B-H, compared there with the G=0.52 column).

| No. | x (mm) | y (mm) | z (mm) | G=0.52 (T) | G=0.47 (T) | NGSolve sim (T) |
|---|---|---|---|---|---|---|
| 1 | 0.0≤x≤1.6 | −25.0≤y≤25.0 | 0.0 | 1.333 | 1.354 | 1.350 |
| 2 | " | " | 10.0 | 1.329 | 1.339 | 1.340 |
| 3 | " | " | 20.0 | 1.286 | 1.304 | 1.307 |
| 4 | " | " | 30.0 | 1.225 | 1.245 | 1.252 |
| 5 | " | " | 40.0 | 1.129 | 1.138 | 1.163 |
| 6 | " | " | 50.0 | 0.985 | 0.982 | 1.028 |
| 7 | " | " | 60.0 | 0.655 | 0.674 | 0.685 |
| 8 | 2.1 | 15.0≤y≤65.0 | 60.0≤z≤63.2 | 0.259 | 0.263 | 0.261 |
| 9 | 10.0 | " | " | 0.453 | 0.451 | 0.484 |
| 10 | 20.0 | " | " | 0.554 | 0.563 | 0.582 |
| 11 | 30.0 | " | " | 0.637 | 0.641 | 0.654 |
| 12 | 40.0 | " | " | 0.698 | 0.706 | 0.716 |
| 13 | 50.0 | " | " | 0.755 | 0.763 | 0.771 |
| 14 | 60.0 | " | " | 0.809 | 0.819 | 0.821 |
| 15 | 80.0 | " | " | 0.901 | 0.907 | 0.905 |
| 16 | 100.0 | " | " | 0.945 | 0.958 | 0.949 |
| 17 | 110.0 | " | " | 0.954 | 0.968 | 0.958 |
| 18 | 122.1 | " | " | 0.956 | 0.968 | 0.966 |
| 19 | 122.1≤x≤125.3 | 15.0≤y≤65.0 | 60.0 | 0.960 | 0.971 | 0.963 |
| 20 | " | " | 50.0 | 0.965 | 0.973 | 0.971 |
| 21 | " | " | 40.0 | 0.970 | 0.982 | 0.975 |
| 22 | " | " | 30.0 | 0.974 | 0.985 | 0.984 |
| 23 | " | " | 20.0 | 0.981 | 0.991 | 0.991 |
| 24 | " | " | 10.0 | 0.984 | 0.995 | 0.992 |
| 25 | " | " | 0.0 | 0.985 | 0.995 | 0.992 |

- **Status.** Measured columns CONFIRMED from the page image. NGSolve column CONFIRMED from the page's printed output, for example "measurement 1: sim 1.350, msm 1.330, rel. err 1.524". NGSolve rounds measured value 1 to 1.33.
- **NOT FOUND:** measured TEAM 13 values for 3000 AT. They are in Nakata & Fujiwara's COMPEL summary, which is paywalled and was not downloaded.

#### TEAM 20: 3-D static force problem (centre pole in a yoke)

PDF: https://www.compumag.org/wp/wp-content/uploads/2018/06/problem20.pdf

**Problem statement (p. 1).** CONFIRMED.
- "The center pole and yoke are made of steel. The coil is excited by a dc current. The ampere-turns are 1000, 3000, 4500 and 5000 which is sufficient to saturate the steel."
- "The curve at high flux densities (B>2.3T) cannot be measured and is approximated by the following equation: B = µ0H + Ms (1) where µ0 is the magnetic constant and Ms is the saturation magnetization (2.16T)."

**B-H data: "Table 1 Typical data of B-H curve" (PDF p. 5), 38 points.** Pairs B (T) / H (A/m), CONFIRMED.
- 0.0/0, 0.01/27, 0.025/58, 0.05/100, 0.10/153, 0.15/185, 0.20/205
- 0.30/233, 0.40/255, 0.50/285, 0.60/320, 0.70/355, 0.80/405, 0.90/470
- 1.00/555, 1.10/673, 1.20/836, 1.30/1065, 1.35/1220, 1.40/1420, 1.45/1720
- 1.50/2130, "1,55" [sic]/2670, 1.60/3480, 1.65/4500, 1.70/5950, 1.75/7650, 1.80/10100
- 1.85/13000, 1.90/15900, 1.95/21100, 2.00/26300, 2.05/32900, 2.10/42700, 2.15/61700
- 2.20/84300, 2.25/110000, 2.30/135000

**Evaluation positions (Tables 2–4, PDF pp. 7–8).** CONFIRMED.
- "P1 0.0 0.0 25.75"; "P2 12.5 5.0 25.75".
- "α−β −12.5≤x ≤12.5 −5.0≤y≤5.0 75.0"; "γ−δ 38.5≤x ≤63.5 −12.5≤y≤12.5 75.0".
- Bx along a–b at "13.0 4.0" for z = "120.0" to "130.0", and along c–d.
- Table 5 asks for "z-directional components Fz of force" in "electromagnetic force (Nm)" [sic: newtons].

**Geometry, Fig. 1 (PDF p. 2).** The labels were read from a low-resolution scan, so verify them before building. Status: CONFIRMED (figure label).
- Widths 50 / 27 / 50 mm (yoke total 127 mm in x).
- Yoke parts 25 mm thick. Yoke depth 25 mm in y; window height 100 mm.
- Centre pole 25 × 10 mm in plan, 98.5 mm long, with a 1.5 mm gap at its base.
- Coil 18 mm wide, plan 39 mm inner / 75 mm outer, corner radii "R5" and "R23"; clearances 7 mm to the pole, 1 mm to the yoke, 1.7 mm top and bottom.

These dimensions are consistent with the table coordinates (INFERRED, my check):
- The yoke leg at 38.5–63.5 mm is 25 mm thick and ends at 127/2 = 63.5 mm.
- P1 at z = 25.75 = 25 + 1.5/2 sits in the middle of the 1.5 mm gap.
- The pole half-width 12.5 mm plus the 7 mm gap gives the coil inner half-width 19.5 = 39/2 mm.

**Measured results.** The primary source is Takahashi, Nakata & Morishige, COMPEL 14 (1995) 57–75, which is paywalled and was not used. The values below are quoted from a public secondary paper: K. M. Prasad (Integrated Engineering Software) and K. R. Davey (Georgia Tech), "A Boundary Element Analysis of TEAM Problem No. 20: Static Force Calculation", https://integratedsoft.com/documents/tech_2ax.pdf, Tables I–III, PDF pp. 5–6. Status: CONFIRMED in that paper. It is a vendor paper; the "measured" columns are what it reports.

| AT | Fz measured (N) | Fz BEM (N) | Bz P1 measured | Bz P1 BEM | Bz P2 measured | Bz P2 BEM | avg Bz α–β measured | α–β BEM | avg Bz γ–δ measured | γ–δ BEM |
|---|---|---|---|---|---|---|---|---|---|---|
| 1000 | 8.1 | 7.61 | 0.36 | 0.303 | 0.24 | 0.242 | 0.72 | 0.713 | 0.13 | 0.132 |
| 3000 | 54.4 | 52.41 | 0.84 | 0.797 | 0.63 | 0.613 | 1.75 | 1.79 | 0.36 | 0.357 |
| 4500 | 75.0 | 73.65 | 0.99 | 0.955 | 0.72 | 0.694 | 2.01 | 2.01 | 0.43 | 0.44 |
| 5000 | 80.1 | 79.38 | 1.03 | 0.993 | 0.74 | 0.714 | 2.05 | 2.06 | 0.46 | 0.462 |

- Quoted Table I header: "Table I Fz force Calculations \| Amps (AT) \| Force (Nt) Computed \| F measured".
- Table III is printed with the wrong title "Table III Bz at points P1 and P2" [sic]. Its columns are the α–β and γ–δ averages.
- The flux density units are not printed. They are tesla by magnitude (INFERRED).
- The BEM force is 6 % below the measured value at 1000 AT and 1 % below at 5000 AT (my calc).

#### TEAM 7: asymmetrical conductor with a hole (eddy currents; only if the app adds time-harmonic solves)

PDF: https://www.compumag.org/wp/wp-content/uploads/2018/06/problem7.pdf. The PDF is a scan.

**Inputs and geometry.** CONFIRMED.
- "Table 1 Input parameters": "Conductivity σ (S/m) \| 3.526x10^7"; "Exciting current I_0 (AT) \| 2742"; "Frequency f (Hz) \| 50, 200" (PDF p. 8).
- Fig. 1 labels (PDF p. 3), "aluminum (σ=3.526x10^7(S/m))":
  - Plate 294 × 294 mm, 19 mm thick.
  - Hole 108 × 108 mm at 18 mm from the x and y edges.
  - Coil "(2742(AT))": 25 mm wide, inner opening 150 mm, corners "R25"/"R50", 100 mm high, 30 mm above the plate.
- **INFERRED from the drawing.** The coil's outer edges line up with x = 294 and y = 0. That places the coil outer footprint at x 94–294 mm, y 0–200 mm, and the coil at z 49–149 mm. J = 2742 AT / 2500 mm² = 1.097 A/mm² (my calc).

**Measured Bz in gauss along A1–B1 (y = 72 mm, z = 34 mm).** "Z-components Bz(G) of flux densities (a) line A1-B1 (y=72mm,z=34mm)", PDF p. 15. CONFIRMED.

| No. | x (mm) | 50 Hz, ωt=0° | 50 Hz, ωt=90° | 200 Hz, ωt=0° | 200 Hz, ωt=90° |
|---|---|---|---|---|---|
| 1 | 0.0 | −4.90 | −1.16 | −3.63 | −1.38 |
| 2 | 18.0 | −17.88 | 2.84 | −18.46 | 1.20 |
| 3 | 36.0 | −22.13 | 4.15 | −23.62 | 2.15 |
| 4 | 54.0 | −20.19 | 4.00 | −21.59 | 1.63 |
| 5 | 72.0 | −15.67 | 3.07 | −16.09 | 1.10 |
| 6 | 90.0 | 0.36 | 2.31 | 0.23 | 0.27 |
| 7 | 108.0 | 43.64 | 1.89 | 44.35 | −2.28 |
| 8 | 126.0 | 78.11 | 4.97 | 75.53 | −1.40 |
| 9 | 144.0 | 71.55 | 12.61 | 63.42 | 4.17 |
| 10 | 162.0 | 60.44 | 14.15 | 53.20 | 3.94 |
| 11 | 180.0 | 53.91 | 13.04 | 48.66 | 4.86 |
| 12 | 198.0 | 52.62 | 12.40 | 47.31 | 4.09 |
| 13 | 216.0 | 53.81 | 12.05 | 48.31 | 3.69 |
| 14 | 234.0 | 56.91 | 12.27 | 51.26 | 4.60 |
| 15 | 252.0 | 59.24 | 12.66 | 53.61 | 3.48 |
| 16 | 270.0 | 52.78 | 9.96 | 46.11 | 4.10 |
| 17 | 288.0 | 27.61 | 2.36 | 24.96 | 0.98 |

- The PDF also tabulates Bz along A2–B2 (PDF p. 15), and eddy-current densities Jy along A3–B3 and A4–B4 (PDF p. 14).
- The problem's template (Table 2) has an f = 0 Hz column, but no measured DC column is printed. TEAM 7 is therefore not a magnetostatic benchmark.

### 3c. Permanent magnet with a closed form (axial field of a cylinder)

**Source 1: J. M. Camacho and V. Sosa, "Alternative method to calculate the magnetic field of permanent magnets with azimuthal symmetry".** Rev. Mex. Fís. E 59 (2013) 8–17, open access: https://rmf.smf.mx/ojs/index.php/rmf-e/article/download/4692/5953/14417. CONFIRMED.
- p. 11, cylinder of radius R and length L, with the origin O on the bottom face and the magnet occupying 0 ≤ z′ ≤ L (their Fig. 3): "Finally, the field on the z axis is given by: B(z) = (µ_0 M/2) ( z/√(z^2+R^2) − (z−L)/√((z−L)^2+R^2) ) (7)"
- p. 13, "TABLE I. Volumetric magnetization and dimensions of all magnets used in this work.": "Cylinder \| 0.830 ± 0.031 \| R = 3.81, L = 1.27" (µ_0M in T, dimensions in cm).
- p. 12, measurement: "We measured the magnetic field using a gaussmeter with an estimated accuracy of ±5%."
- p. 13: "...magnets was obtained accordingly by scaling each theoretical function (Eqs. (5), (7), (9) and (11)) to its corresponding measured field." The magnetisation was therefore fitted to the data; the agreement in their Fig. 6 is not an independent validation. Their measured B(z) points appear only as a plot, so no measured numbers are quoted here.

**Source 2: supermagnete (Webcraft GmbH) FAQ, "How do you calculate the magnetic flux density?"** https://www.supermagnete.de/eng/faq/How-do-you-calculate-the-magnetic-flux-density. A commercial page. CONFIRMED (LaTeX source on the page).
- Cylinder: "Formula for the B field on the symmetry axis of an axially magnetised cylinder magnet (disc or rod): B = (B_r/2)((D+z)/√(R^2+(D+z)^2) − z/√(R^2+z^2))", with "Br: Remanence field", "z: Distance from a pole face on the symmetrical axis", "D: Thickness (or height) of the cylinder", "R: Semi-diameter (radius) of the cylinder".
- Ring: "B = (B_r/2)[(D+z)/√(R_a^2+(D+z)^2) − z/√(R_a^2+z^2) − ((D+z)/√(R_i^2+(D+z)^2) − z/√(R_i^2+z^2))]"
- Block: "B = (B_r/π)[arctan(LW/(2z√(4z^2+L^2+W^2))) − arctan(LW/(2(D+z)√(4(D+z)^2+L^2+W^2)))]"
- Sphere: "B = B_r (2/3) R^3/(R+z)^3", where "z: Distance from the sphere edge on the symmetry axis".

**Source 3: uniformly magnetised sphere (Fitzpatrick, https://farside.ph.utexas.edu/teaching/jk1/lectures/node61.html).** CONFIRMED.
- Outside: "B(r>a) = (μ_0/4π)[ −m/r^3 + 3(m·r) r/r^5 ], (731)" with "m = (4/3) π a^3 M. (732)"
- Inside: "H = −M/3, (733)" and "B = (2/3) μ_0 M. (734)"

**DERIVED (my calc)**
- **The two cylinder formulas are the same.** Put Camacho's z = L + z_s, where z_s is the distance from the top face, and B_r = μ_0M (ideal magnet, recoil μ_r = 1). Camacho's Eq. (7) then becomes the supermagnete form. I checked this numerically in the table below.
- **The sphere formula agrees with Fitzpatrick.** On the axis, the dipole field of Eq. (731) is μ_0 m/(2π r³) = (2/3) μ_0 M a³/r³, which is the supermagnete sphere form with r = R + z.
- **Benchmark: Camacho's cylinder**, μ_0M = 0.830 T, R = 38.1 mm, L = 12.7 mm:

| Distance from pole face z (mm) | B on axis (T), both formulas |
|---|---|
| 0 (face centre) | 0.13123 |
| 5 | 0.12085 |
| 10 | 0.10706 |
| 20 | 0.07740 |
| 50 | 0.02457 |
| 100 | 0.00534 |
| centre of the magnet (z′ = L/2, inside) | 0.13645 |

- **Sphere example** (Camacho's sphere, "μ_0M = 0.933 ± 0.044", "R=1.5" cm), using B = B_r(2/3)R³/(R+z)³: z = 0: 0.6220 T; z = 5 mm: 0.2624 T; z = 10 mm: 0.1344 T. Inside, Eq. (734) gives (2/3)·0.933 = 0.6220 T, uniform.

**For a FEM check (GetDP, FEniCSx)**
- Model the magnet as a uniform M (or B_r with recoil μ_r = 1) in air, with a far boundary of at least about 5–10 magnet sizes.
- Compare B_z on the axis with the table.
- Real NdFeB has a recoil μ_r of about 1.05, which shifts the result by a few percent. That recoil value was not sourced in this session.

---

## Sources tried and not used

| Source | What happened | Action |
|---|---|---|
| Orfanidis, "Electromagnetic Waves and Antennas" (www.ece.rutgers.edu/~orfanidi/ewa/…) | HTTP 404; the eceweb1.rutgers.edu mirror returned 403 | Dropped (rule: no archives or workarounds) |
| Michigan State PHY481 lecture PDF (sphere in a field) | Incapsula bot wall | Dropped; Fitzpatrick and Rochester used instead |
| L. B. Cebik 3-element Yagi NEC-4 tables, re-hosted at antenna2.github.io | Opened; NEC-4 rather than NEC-2, a re-hosted copy, and the page restricts reproduction | Not used |
| Scribd copies of lecture notes | Not attempted (bot wall) | — |
| Nakata/Takahashi COMPEL summaries for TEAM 13 and TEAM 20 (Emerald) | Paywalled | Not downloaded; TEAM 20 measured values taken from the public IES paper |
| ANSI/ANS-6.4.3 standard | Licensed | Not downloaded; the public NUREG/CR-5740 was used |
| Ansys LS-DYNA TEAM 13/20 example pages | Results shown only as images (plots) | Not used for numbers |

## Not sourced / open items

1. **Small loop.** No public worked numeric example was found. The 0.788 Ω and 50.4 Ω values are my calculations. Nikolova's "≈ 0.5 Ω" at λ/30 disagrees with her own Eq. (12.28), which gives about 0.38 Ω.
2. **3-element Yagi.** No public NEC-2 output exists for the Stutzman & Thiele 3-element row, nor for NBS TN 688's 0.4λ design. TN 688 does not give the driven element length. The NEC-2 cross-check found is for the 5-element row.
3. **Neutron data libraries.** The JENDL-5 values were not cross-checked against ENDF/B-VII.1 or VIII.0, the libraries OpenMC and Geant4 actually load. The commonly quoted Σ_R(water) = 0.103 cm⁻¹ was not found in an opened source; the derived value is 0.100 cm⁻¹.
4. **Concrete.** Σ_t at 14 MeV for concrete was not derived, because it needs a composition (not fetched). Only the fast-neutron relaxation length of 11.8 cm for ordinary concrete of density 2.47 is given.
5. **Multi-layer slab.** No public reference with published flux or dose values was found. Only exact uncollided formulas and approximate buildup-combination rules are given.
6. **TEAM 13.** No public measured data at 3000 AT. The official PDF contains two B-H data sets.
7. **TEAM 20.** The measured values come from a secondary vendor paper. The geometry labels were read from a low-resolution scan; they are consistent with the table coordinates.
8. **NdFeB recoil permeability.** The value of about 1.05 was not sourced.

---

## Summary table

| Topic | Benchmark chosen | Key numbers | Source |
|---|---|---|---|
| 1a Monopole over perfect ground | Image theory: Z_mono = ½ Z_dip; NEC-2 perfect-ground example | λ/4: 36.5 + j21.25 Ω (from 73 + j42.5 Ω); D = 3.28 (5.15 dBi). NEC-2 Ex. 1 dipole (a = 0.001λ, 7 seg): 82.70 + j46.31 Ω. NEC-2 Ex. 3 over perfect ground: 106.44 + j9.91 Ω, average gain 2.028 (should be 2) | UofT ECE422 14-monopole.pdf p. 4 and 07-halfwave.pdf p. 5; Nikolova L09 PDF pp. 12, 23–24; nec2.org nec2prt3.pdf PDF pp. 82–94 |
| 1b Small loop | R_r = 31171(A/λ²)² = 20π²(C/λ)⁴ (my algebra); N² scaling | a = λ/25: 0.7876 Ω (exact uniform-current 0.7777 Ω); 8 turns: 50.40 Ω; C = 0.1λ: 0.01974 Ω; D = 1.5 | Nikolova L12 eqs. (12.8)–(12.11), (12.26), (12.28); UKY EE522 notes (31200 rounding) |
| 1c 3-element Yagi | NBS TN 688 measured 0.4λ design; Stutzman & Thiele computed table; public 4nec2/NEC-2 run of the 5-element row | TN 688: R 0.482λ, D 0.424λ, spacing 0.2λ/0.2λ, d = 0.0085λ, 400 MHz, 7.1 dBd (≈9.26 dBi), F/B ≈ 8 dB, beamwidths 57°/72°. S&T 3-el: 0.25λ spacing, 0.479/0.453/0.451λ, d = 0.005λ, 9.4 dB, F/B 5.6 dB, 22.3 + j15.0 Ω. 5-el NEC-2: 9.31 dBi, 9.03 + j28.9 Ω (table: 10.0 dB, 9.6 + j13.0 Ω) | tf.nist.gov/general/pdf/451.pdf Table 1 p. 7 and pp. 1–2, 16; my.ece.utah.edu/~ece5324/typed_hw3.pdf p. 5; ece.utah.edu/~ece5324/necode.pdf slides 30–34 |
| 1d NEC-2 ground cards | GN 1 + GE 1 for a perfect ground; PyNEC gn_card / geometry_complete | GN IPERF 1 = "perfectly conducting ground"; GE 1 = base current interpolated to its image; no segment may lie below or in z = 0; average gain 2 over a perfect ground | nec2.org gn.html, ge.html, nec2prt3.pdf; PyNEC context_clean.py; nec2++ nec_context.h |
| 2a Neutron slab | Uncollided T = exp(−Σ_t x) with JENDL-5 σ_t(14 MeV); removal cross sections | σ_t(14 MeV): H 0.6876, O-16 1.611, C-12 1.304, Fe-56 2.610, Pb-208 5.310 b. Σ_t (my calc): water 0.0998, PE 0.1071, Fe 0.2213, Pb 0.1747 cm⁻¹. σ_R: H 1.00, O 0.99, C 0.81, Fe 1.98, Pb 3.53 b; Σ_R (my calc): water 0.100, Fe 0.1685, Pb 0.1169, PE 0.113 cm⁻¹; concrete λ = 11.8 cm | wwwndc.jaea.go.jp/jendl/j5/elm/Table/…; ANL-6000 Tables 4.2, 4.3, 4.5 and eq. 3.26; NIST densities and abundances |
| 2b Point source, infinite medium | NUREG/CR-5740 exposure buildup (ANS-6.4.3 data, public NRC report) plus Goldstein–Wilkins dose buildup | 1 MeV, exposure B_D at 1/4/10/20 mfp: water 2.08/7.68/26.1/74.0; iron 1.85/5.30/15.8/41.3; lead 1.38/2.19/3.51/5.27. μ/ρ (no coherent) at 1 MeV: water 0.07062, Fe 0.05957, Pb 0.06844 cm²/g | osti.gov/servlets/purl/5441669 Table 3 pp. II-33, II-40, II-42 and Table 1a; ANL-6000 Table 5.6 |
| 2c Point-kernel formula | Φ = Q₀ e^(−σR)/(4πR²) | uncollided; σ = total macroscopic cross section; multi-layer exp(−Σμᵢtᵢ) | ANL-6000 eq. 3.26 (p. 59); BYU Ch.E 412 Lecture 12 slides 12–13 |
| 3a Sphere in a uniform field | B_in = 3μ_r/(μ_r+2) B₀ | μ_r = 10: 2.5; 100: 2.941; 1000: 2.994; H_in = 3/(μ_r+2) H₀; μ₀M = 3(μ_r−1)/(μ_r+2) B₀ | Fitzpatrick node62 eqs. (737)–(740); Rochester PHY415 Unit 3-4-S (3.4.S.15) |
| 3b TEAM 13 | Steel plate and channels, 1000/3000 AT, 27-point B-H | Measured average B at 1000 AT, G = 0.52 mm: plate 1.333→0.655 T (z 0→60), channel top 0.259→0.956 T, side 0.960→0.985 T; J = 0.4/1.2 A/mm² | compumag.org problem13.pdf pp. 1, 3, 5, 13–15; NGSolve TEAM-13 page (computed) |
| 3b TEAM 20 | Centre-pole force, 1000–5000 AT, 38-point B-H | Measured Fz 8.1/54.4/75.0/80.1 N; Bz P1 0.36/0.84/0.99/1.03 T; P2 0.24/0.63/0.72/0.74 T; centre-pole average 0.72/1.75/2.01/2.05 T | compumag.org problem20.pdf; integratedsoft.com tech_2ax.pdf Tables I–III |
| 3b TEAM 7 (eddy current, optional) | Al plate with a hole, 2742 AT, 50/200 Hz | σ = 3.526e7 S/m; measured Bz along A1–B1, for example x = 126 mm: 78.11 G (50 Hz, ωt = 0°) | compumag.org problem7.pdf pp. 3, 8, 15 |
| 3c Permanent magnet | On-axis cylinder field B = (B_r/2)[(D+z)/√(R²+(D+z)²) − z/√(R²+z²)] | Camacho cylinder (μ₀M = 0.830 T, R = 38.1 mm, L = 12.7 mm): face 0.1312 T, 10 mm 0.1071 T, 50 mm 0.0246 T (my calc); sphere: B = (2/3)μ₀M inside, dipole outside | Camacho & Sosa, Rev. Mex. Fís. E 59 (2013) eq. (7) and Table I; supermagnete FAQ; Fitzpatrick node61 eqs. (731)–(734) |

---

## B9 implementation (2026-12-10): neutrons, layered slabs, point source

Owner request 2026-12-10: "finish engineering for ... radiation gamma slab only". Built in `solverstudio/modules/radiation/` (`openmc_slab.py`, `geant4_slab.py`, `openmc_point.py`, `geant4_point.py`, `xs_lib.py`), `solverstudio/modules/systems/domains.py` (`rad_*`) and `solverstudio/gui/param_domains.py` (`RadiationSpec`). Benchmarks: `tests/bench_radiation_b9.py`; GUI: `tests/gui_smoke_radiation_b9.py`. Status markers as at the top of this file.

### B9-1. What each code loads (sources)

| Item | Verbatim quote | URL | Status |
|---|---|---|---|
| OpenMC library | "This library includes incident neutron, photoatomic, atomic relaxation, and thermal scattering data from ENDF/B-VIII.0." / "All ACE files were produced using NJOY 2016.68." / "Incident neutron data is available at six temperatures: 250 K, 293.6 K, 600 K, 900 K, 1200 K, and 2500 K." | https://openmc.org/data/ | CONFIRMED |
| OpenMC electrons | electron_treatment: "Whether to deposit all energy from electrons locally ('led') or create secondary bremsstrahlung photons ('ttb')." | https://docs.openmc.org/en/stable/pythonapi/generated/openmc.Settings.html | CONFIRMED |
| OpenMC energy cut-off | cutoff: "Value of energy should be a float indicating energy in eV below which particle type will be killed." | same page | CONFIRMED |
| OpenMC photon interactions | "Photons undergo four basic interactions as they pass through matter: coherent (Rayleigh) scattering, incoherent (Compton) scattering, photoelectric effect, and pair/triplet production." | https://docs.openmc.org/en/stable/methods/photon_physics.html | CONFIRMED |
| Geant4 11.4 data sets | dataset list: "G4NDL" ("G4NDL-4.7.1"), "G4EMLOW" ("G4EMLOW-8.8"); G4NDL link `https://cern.ch/geant4-data/datasets/G4NDL.4.7.1.tar.gz` | https://geant4.web.cern.ch/download/11.4.0.html | CONFIRMED (the versions installed in WSL: `~/.geant4_pybind/G4NDL4.7.1`, `G4EMLOW8.8`; geant4_pybind reports `geant4-11-04-patch-01`) |
| G4NDL base library | "Neutron cross-sections and final states are obtained from JEFF-3.3." and "previously, before release 10.6, they were based mainly on ENDF/B-VII.1." | https://geant4.web.cern.ch/download/data_files_citations | CONFIRMED |
| G4NDL README (inside the data set) | G4NDL4.7.1: "As G4NDL4.7 (see below), except the following two changes"; README.old3 (G4NDL4.6): "G4NDL4.6 neutron cross sections and final states have been obtained from JEFF-3.3 [1]. The previous release, G4NDL4.5, was based mainly on ENDF/B-VII.1 [2]." | read from `~/.geant4_pybind/G4NDL4.7.1/README` and `README.old3` (the tar file above) | CONFIRMED |
| Geant4 Livermore photon data | "Livermore models data (except for the photoelectric_angular module) are derived from the Livermore data libraries:" ... "EPDL97 - Evaluated Photon Data Library" | https://geant4.web.cern.ch/download/data_files_citations | CONFIRMED |
| QGSP_BIC_HP | "identical to QGSP_BIC except that neutrons of 20 MeV and lower use the High Precision neutron models" "and cross sections to describe elastic and inelastic scattering, capture and fission." "The G4NDL database is required for this physics list." | https://geant4.web.cern.ch/documentation/dev/plg_html/PhysicsListGuide/reference_PL/QGSP_BIC.html | CONFIRMED |
| Neutron time cut | "Neutrons may be killed if they fall below the energy cut (zero by default)" "or above the time cut (10 microsecond by default)." | same page | CONFIRMED |
| How Geant4 HP builds an element's cross section (Geant4 11.4.1 source) | constructor: `precision = 0.02;` - but `Init()` calls no `ThinOut` (the tables are not thinned); each isotope is merged into the element with `Harmonise(theElasticData, theBuffer);` (energy grids merged, values summed) | https://raw.githubusercontent.com/Geant4/geant4/v11.4.1/source/processes/hadronic/models/particle_hp/src/G4ParticleHPElementData.cc | CONFIRMED (code) |
| How Geant4 HP reads an isotope (same source) | `G4double abundance = abun / 100.;` ... `theChannelData->Init(theChannel, nData, CLHEP::eV, abundance * CLHEP::barn);`; hydrogen given another isotope's file: `if (Z == 1 && (aFile.GetZ() != Z || aFile.GetA() != A)) {` ... `// 080901 TKDB No more necessary below protection, cross sections set to 0`; channels from `baseName + "/Fission"` (only `Z > 87`), `"/Capture"`, `"/Elastic"`, `"/Inelastic"` | https://raw.githubusercontent.com/Geant4/geant4/v11.4.1/source/processes/hadronic/models/particle_hp/src/G4ParticleHPIsoData.cc | CONFIRMED (code) |

So the G4NDL Sigma_t below - each isotope's Elastic + Inelastic + Capture (+ Fission) file, linear between points, weighted by abundance, H-1 inelastic = 0 - is what Geant4 itself builds; the Monte Carlo checks N1b-N4b and L2b confirm it to 0.03-0.43 % (within 1.5 sigma).

**Correction to the brief.** G4NDL 4.7.1 is not an ENDF/B-VII.1 base: since Geant4 10.6 (G4NDL 4.6) it is JEFF-3.3. The library-to-library difference measured below is therefore ENDF/B-VIII.0 (OpenMC) against JEFF-3.3 (Geant4).

**What the app runs.**
- Photons: OpenMC photon transport with `electron_treatment = "led"`, photons below 10 keV stopped; Geant4 `G4EmLivermorePhysics` with `/process/em/fluo true` and `/process/em/deexcitationIgnoreCut true`, electrons and positrons stopped where they are made, photons below 10 keV stopped.
- Neutrons: OpenMC continuous-energy transport at 294 K (free-gas target motion; no S(alpha,beta)), neutrons below 1 eV stopped, no photons made; Geant4: the hadronic part of QGSP_BIC_HP (`G4HadronElasticPhysicsHP`, `G4HadronPhysicsQGSP_BIC_HP`, with `G4DecayPhysics`, `G4StoppingPhysics`, `G4IonPhysics`) without its 10 microsecond neutron time cut and without EM physics; every particle but neutrons is stopped where it is made; neutrons below 1 eV are stopped. Both codes therefore leave thermal neutrons out (neither has water / polyethylene thermal-scattering data switched on).

### B9-2. The 14.1 MeV default

| Source | Verbatim quote | Status |
|---|---|---|
| https://en.wikipedia.org/wiki/Deuterium%E2%80%93tritium_fusion | "80% of the energy (14.1 MeV) becomes kinetic energy of the neutron traveling at 1/6 the speed of light." (the sentence carries no citation) | CONFIRMED |
| https://hyperphysics.gsu.edu/hbase/NucEne/fusion.html (Georgia State University; the Wikipedia page's reference [1]) | "With a total yield of 17.59 MeV for this reaction, the neutron carries 79.87% of the yield." | CONFIRMED |

DERIVED (my calc): 0.7987 x 17.59 MeV = 14.05 MeV for a reaction at rest. "14.1 MeV" is the usual rounded value (the beam's kinetic energy in a D-T generator adds to it). The study default is 14.1 MeV; the JENDL-5 column of 2a is at 14.0 MeV.

### B9-3. Neutron total cross sections at 14.1 MeV from the data the codes load (DERIVED)

Method (`radiation/xs_lib.py`, run in WSL):
- **ENDF/B-VIII.0 (OpenMC):** for every nuclide OpenMC's `add_element` makes (its natural abundances), the sum of the non-redundant reactions of the HDF5 file at 294 K, linear in energy between the file's points (how OpenMC builds its total). Atom densities as OpenMC's C++ code computes them from g/cm3: atomic weight ratio x neutron mass (1.00866491595 u), N_A = 0.6022140857e24.
- **G4NDL 4.7.1 (Geant4 HP):** per isotope, Elastic + Inelastic + Capture (+ Fission) cross-section files, linear between points; Geant4 NIST material composition (`G4NistManager.GetIsotopeAbundance`). C-12 has no file: the natural-carbon file `6_nat_Carbon` is used (as Geant4 does); H-1 has no inelastic file (no inelastic channel).
- These are the exact Sigma_t of each data set; no Monte Carlo is involved.

| Material (density) | Sigma_t ENDF/B-VIII.0 (1/cm) | Sigma_t G4NDL 4.7.1 (1/cm) | G4NDL vs ENDF | JENDL-5, 14.0 MeV (2a, information) |
|---|---|---|---|---|
| Water (1.000) | 0.098892 | 0.098905 | +0.013 % | 0.09982 (+0.94 %) |
| Polyethylene (0.930) | 0.107337 | 0.107358 | +0.019 % | 0.10705 (-0.27 %) |
| Iron (7.874) | 0.218637 | 0.219588 | +0.435 % | 0.22134 (+1.24 %) |
| Lead (11.35) | 0.176253 | 0.175716 | -0.305 % | 0.17472 (-0.87 %) |

Per nuclide at 14.1 MeV (barn), ENDF/B-VIII.0 / G4NDL: H-1 0.68303 / 0.68275; H-2 0.80566 / 0.79827; C-12 1.32050 / 1.32049 (nat file); C-13 1.42218 / 1.57711; O-16 1.59302 / 1.59305; O-17 1.68209 / 1.65314; O-18 1.20495 / 1.67659; Fe-54 2.50769 / 2.59564; Fe-56 2.57908 / 2.58275; Fe-57 2.56875 / 2.68934; Fe-58 2.65971 / 2.70861; Pb-204 5.25218 / 5.25268; Pb-206 5.27800 / 5.32260; Pb-207 5.29088 / 5.33803; Pb-208 5.39800 / 5.32650. The main isotopes agree within 0.14 % (Fe-56), 0.04 % (H-1), 0.002 % (O-16); the minor ones differ most (O-18 +39 %, Fe-57 +4.7 %, Fe-54 +3.5 %, C-13 +11 %), and lead's isotopes split +0.8 % (206, 207) / -1.3 % (208).

The study's tolerance on the uncollided transmission between the two codes is 2 % plus |exp(-sum (Sigma_G4NDL - Sigma_ENDF) t) - 1| (`domains.rad_library_shift`), e.g. +0.95 % more for 10 cm of iron, 0.54 % for 10 cm of lead.

### B9-4. Photon attenuation at 1 MeV (DERIVED) and polyethylene (CONFIRMED)

mu/rho (cm2/g) at 1 MeV, with / without coherent scattering:

| Medium | ENDF/B-VIII.0 photo-atomic (OpenMC, `xs_lib.py`) | Geant4 Livermore (G4EmCalculator: phot + compt + conv (+ Rayl)) | NIST XCOM (with) / NUREG/CR-5740 Table 1a (without) |
|---|---|---|---|
| Water | 7.06367e-2 / 7.05802e-2 | 7.06363e-2 / 7.05802e-2 | 7.072e-2 / 7.062e-2 |
| Iron | 5.98703e-2 / 5.94354e-2 | 5.98713e-2 / 5.94365e-2 | 5.995e-2 / 5.957e-2 |
| Lead | 7.07575e-2 / 6.79772e-2 | 7.07481e-2 / 6.79678e-2 | 7.102e-2 / 6.844e-2 |
| Aluminium | 6.13996e-2 / 6.12555e-2 | 6.13997e-2 / 6.12556e-2 | 6.146e-2 / - |
| Polyethylene | 7.25471e-2 / 7.25137e-2 (rho 0.93) | 7.25495e-2 / 7.25161e-2 (G4_POLYETHYLENE) | 7.262e-2 / - |

- The two codes' photon data agree within 0.02 %. The tables differ from them by up to 0.37 % (lead, with coherent) and 0.68 % (lead, without coherent): 2.7 % in exp(-mu r) at 4 mean free paths, 6.8 % at 10. "Exact" therefore names its data set: the point-source uncollided flux uses mu without coherent scattering of ENDF/B-VIII.0 (the data both codes load); NUREG/CR-5740's value is shown beside it.
- The gamma beam keeps NIST mu (with coherent) as the study's reference, as before (3 % tolerance); `tests/bench_radiation_b9.py` L1 also checks the codes against the ENDF/B-VIII.0 values within 3 sigma + 0.1 %.

**NIST, polyethylene** (https://physics.nist.gov/PhysRefData/XrayMassCoef/ComTab/polyethylene.html, "Polyethylene", columns "Energy (MeV) | μ/ρ (cm2/g) | μen/ρ (cm2/g)"), CONFIRMED:
- "5.00000E-01  9.947E-02  3.390E-02"
- "1.00000E+00  7.262E-02  3.190E-02"
- "2.00000E+00  5.064E-02  2.677E-02"

Density, NIST Table 2 (https://physics.nist.gov/PhysRefData/XrayMassCoef/tab2.html), CONFIRMED: "Polyethylene | 0.57033 | 57.4 | 9.300E-01 | 1: 0.143716 6: 0.856284". Geant4's `G4_POLYETHYLENE` has 0.94 g/cm3, so Geant4 builds polyethylene from C + 2 H at 0.930.

### B9-5. Exposure response for the buildup factor (CONFIRMED + DERIVED)

NIST, dry air (https://physics.nist.gov/PhysRefData/XrayMassCoef/ComTab/air.html, "Air, Dry (Near Sea Level)", columns "Energy (MeV) | μ/ρ (cm2/g) | μen/ρ (cm2/g)"), the rows used (10 keV - 2 MeV), CONFIRMED (read twice):

| Energy (MeV) | μ/ρ | μen/ρ |
|---|---|---|
| 1.00000E-02 | 5.120E+00 | 4.742E+00 |
| 1.50000E-02 | 1.614E+00 | 1.334E+00 |
| 2.00000E-02 | 7.779E-01 | 5.389E-01 |
| 3.00000E-02 | 3.538E-01 | 1.537E-01 |
| 4.00000E-02 | 2.485E-01 | 6.833E-02 |
| 5.00000E-02 | 2.080E-01 | 4.098E-02 |
| 6.00000E-02 | 1.875E-01 | 3.041E-02 |
| 8.00000E-02 | 1.662E-01 | 2.407E-02 |
| 1.00000E-01 | 1.541E-01 | 2.325E-02 |
| 1.50000E-01 | 1.356E-01 | 2.496E-02 |
| 2.00000E-01 | 1.233E-01 | 2.672E-02 |
| 3.00000E-01 | 1.067E-01 | 2.872E-02 |
| 4.00000E-01 | 9.549E-02 | 2.949E-02 |
| 5.00000E-01 | 8.712E-02 | 2.966E-02 |
| 6.00000E-01 | 8.055E-02 | 2.953E-02 |
| 8.00000E-01 | 7.074E-02 | 2.882E-02 |
| 1.00000E+00 | 6.358E-02 | 2.789E-02 |
| 1.25000E+00 | 5.687E-02 | 2.666E-02 |
| 1.50000E+00 | 5.175E-02 | 2.547E-02 |
| 2.00000E+00 | 4.447E-02 | 2.345E-02 |

(The table's "3.20290E-03 ... 18 K" row is the argon K absorption edge, below the 10 keV cut-off.)

NIST section 3 (https://physics.nist.gov/PhysRefData/XrayMassCoef/chap3.html), CONFIRMED (short quotes): energy fluence "ψ = ΦE, where Φ is the photon fluence and E the photon energy"; "The mass energy-absorption coefficient involves the further emission of radiation"; eq. (13) μen/ρ = (1 - g) μtr/ρ.

DERIVED (my reading): NUREG/CR-5740 defines B_D with "The energy response function is that of absorption in air" (2b). The energy absorbed in air per unit fluence is E x μen/ρ(air), so B_X(r) = ∫ φ(r, E) E μen/ρ(E) dE / (φ_unc(r) E0 μen/ρ(E0)), with log-log interpolation in the table (OpenMC `EnergyFunctionFilter(interpolation="log-log")`; Geant4: the same interpolation in numpy on every step). The constant e/W of air cancels.

### B9-6. What "uncollided" means in each study

- **Beam on a slab:** a particle crossing the back face with the full source energy and still along +x (within 1e-5 rad in OpenMC's angle bins; |cos| > 1 - 1e-9 in Geant4). Coherent scattering turns the photon, so it counts as a collision: the exact answer uses mu with coherent scattering (NIST) or Sigma_t (neutrons).
- **Point source:** a photon still at the source energy, in any direction ("coherent scattering is not counted as a collision", as for the published buildup factors: NUREG/CR-5740 §4.1, quoted in 2b). Exact: S exp(-mu r) / (4 pi r^2) averaged over the shell, (exp(-mu r1) - exp(-mu r2)) / (mu V), with mu without coherent scattering. Coherent scattering at 1 MeV turns the photon by a degree or two (lead: 3.9 % of mu); the change in path length it causes is far below the statistical error.
- Rayleigh scattering is left ON in both codes (OpenMC has no switch for it).

### B9-7. Benchmark results (`tests/bench_radiation_b9.py`, full run)

Full run of `python tests/bench_radiation_b9.py`, 2026-12-10 (this worktree; OpenMC 0.15.3, Geant4 11.4.1 via geant4_pybind). Uncertainties are one standard deviation of the Monte Carlo mean. "Exact" means: computed from the data the code loads, as described in B9-3 and B9-4.

**Neutrons, 14.1 MeV pencil beam, one layer (N1-N4).** Uncollided transmission, 10^6 histories per code (Geant4: each history stopped at its first collision). The study (both codes, 50,000 histories, every output) was VERIFIED in all four.

| Case | OpenMC | exact, ENDF/B-VIII.0 | Geant4 | exact, G4NDL | Geant4 vs ENDF exact (library difference predicts) | Totals > 1 eV, OpenMC / Geant4 |
|---|---|---|---|---|---|---|
| N1 water 20 cm | 0.138646 ± 0.000390 (+0.20 %) | 0.138367 | 0.138077 ± 0.000345 (-0.18 %) | 0.138331 | -0.21 % (-0.03 %) | 0.44268 / 0.44160 |
| N2 polyethylene 20 cm | 0.116971 ± 0.000361 (+0.09 %) | 0.116863 | 0.116780 ± 0.000321 (-0.03 %) | 0.116816 | -0.07 % (-0.04 %) | 0.40654 / 0.40720 |
| N3 iron 10 cm | 0.112387 ± 0.000333 (+0.06 %) | 0.112323 | 0.110781 ± 0.000314 (-0.43 %, 1.5 sigma) | 0.111260 | -1.37 % (-0.95 %) | 0.64926 / 0.65126 |
| N4 lead 10 cm | 0.171872 ± 0.000442 (+0.15 %) | 0.171610 | 0.172499 ± 0.000378 (-0.02 %) | 0.172535 | +0.52 % (+0.54 %) | 0.92038 / 0.92548 |

- Tolerances: OpenMC vs its exact answer and Geant4 vs its exact answer, 3 sigma + 0.1 %; Geant4 vs the ENDF/B-VIII.0 answer, 3 sigma + 0.1 % + the measured library difference (0.026 %, 0.040 %, 0.946 %, 0.539 % for N1-N4). All PASS.
- The totals (neutrons above 1 eV leaving the back face) of the two codes agree within 0.55 %; the study's tolerance for them is 3 % (`domains.RAD_N_TOTAL_TOL`).
- Lead shows the library difference directly: Geant4 sits +0.52 % above the ENDF/B-VIII.0 answer, where the cross sections predict +0.54 %, and 0.02 % from its own library's answer.
- JENDL-5 (2a, 14.0 MeV) differs from ENDF/B-VIII.0 at 14.1 MeV by +0.94 % (water), -0.27 % (polyethylene), +1.24 % (iron), -0.87 % (lead): information only.

**Layered slabs (L1, L2).**

| Case | Quantity | OpenMC | Geant4 | Exact | Result |
|---|---|---|---|---|---|
| L1 1 MeV gamma, 2 cm iron + 1 cm lead + 5 cm water, 400,000 histories | uncollided | 0.122275 ± 0.000740 | 0.122980 ± 0.000519 | 0.122564 with the codes' ENDF/B-VIII.0 mu (-0.24 % / +0.34 %, within 3 sigma + 0.1 %); 0.121996 with NIST mu (+0.23 % / +0.81 %, within 3 %) | PASS |
| | photons > 10 keV out of the back face | 0.278365 | 0.279025 | - (codes agree within 0.24 %) | study VERIFIED |
| | mean path in the slab (cm) | 5.22251 | 5.22214 | - (0.007 %) | |
| L2 14.1 MeV neutrons, 10 cm polyethylene + 5 cm iron + 5 cm lead | uncollided, 10^6 histories | 0.047726 ± 0.000283 (+0.56 %, 0.9 sigma) | 0.047601 ± 0.000213 (+0.52 %, 1.2 sigma) | 0.047462 (ENDF/B-VIII.0) / 0.047354 (G4NDL) | PASS |
| | neutrons > 1 eV out of the back face (50,000 histories) | 0.508674 | 0.501160 | - (1.48 %: the largest library effect seen; tolerance 3 %) | study VERIFIED |

Both codes come out about one standard deviation high in L2 while the same materials one at a time (N2-N4) show no offset; with two independent implementations this is taken as chance, and noted.

**1 MeV point source (P1-P3), 10^6 histories per code, shells 0.1 mfp thick out to 11 mfp (the medium 5 mfp further).** Uncollided flux in the shell vs the exact shell average (mu without coherent scattering, ENDF/B-VIII.0): tolerance 3 sigma + 0.5 %. Exposure buildup factor vs NUREG/CR-5740 Table 3 (the Goldstein-Wilkins 1954 value beside it where it exists): tolerance 3 sigma + max(5 %, the spread between the two published sets). The study (both codes at 4 mfp: uncollided flux, total flux, exposure buildup) VERIFIED for all three.

| Medium | Uncollided flux / exact at 1, 2, 4 mfp: OpenMC; Geant4 | Exposure buildup at 1, 2, 4, 7, 10 mfp: OpenMC; Geant4 | NUREG/CR-5740 (Goldstein-Wilkins 1954) |
|---|---|---|---|
| Water | +0.00, -0.10, +0.66 %; -0.07, -0.28, -0.43 % | 2.085, 3.638, 7.760, 16.15, 26.03 (± 0.84); 2.084, 3.636, 7.746, 16.20, 24.99 (± 0.72) | 2.08, 3.62, 7.68, 15.8, 26.1 (2.13, 3.71, 7.68, 16.2, 27.1) |
| Iron | +0.01, -0.04, +0.72 %; -0.04, +0.10, +1.37 % (1.5 sigma) | 1.854, 2.859, 5.345, 10.22, 15.79 (± 0.57); 1.853, 2.861, 5.362, 10.17, 16.66 (± 0.71) | 1.85, 2.85, 5.30, 10.0, 15.8 (1.87, 2.89, 5.39, 10.2, 16.2) |
| Lead | +0.02, -0.08, +0.19 %; +0.28, +0.50, +0.09 % | 1.369, 1.668, 2.184, 2.890, 3.394 (± 0.26); 1.371, 1.671, 2.198, 2.805, 3.728 (± 0.21) | 1.38, 1.68, 2.19, 2.89, 3.51 (1.37, 1.69, 2.26, 3.02, 3.74) |

- Up to 4 mean free paths the two codes agree with each other within 0.3 % and with NUREG/CR-5740 within 1.2 %; at 7 mfp within 3 %; the 10 mfp values carry 3 - 8 % statistics. In lead both codes sit 0.5 - 0.8 % under the published value at 1 - 2 mfp; whether that is the bremsstrahlung both leave out (B9-9 item 6) was not checked.
- At the study's own distance (4 mfp) the codes agree on the uncollided flux within 0.1 - 1.1 %, the total flux within 0.03 - 0.8 % and the exposure buildup within 0.2 - 0.6 %: VERIFIED in all three.

**Pair production, 2 MeV gamma beam on 5 cm lead (L3), 300,000 histories.** Totals (photons > 10 keV out of the back face) OpenMC 0.16216, Geant4 0.16223 (+0.04 %, combined sigma 0.68 %; tolerance 3 sigma + 0.5 %); before Geant4 annihilated positrons where they are born, it came out 2.8 % low (20,000 histories, 1.2 sigma) - at 100,000 histories after the fix +0.8 %. Uncollided 0.073610 / 0.073347 vs exp(-4.606e-2 x 11.35 x 5) = 0.073248 (NIST): +0.49 % / +0.13 %. Study VERIFIED.

**GUI (`tests/gui_smoke_radiation_b9.py`)** - B1-B7 below, ALL PASS (see the test's docstring): the Source and Shield panels with their new choices, three refusals, a neutron run through three layers, a gamma run through two layers (halving ticks across both, at 14.68, 29.37, 38.23 mm as the exact optical depth gives), a point-source run in lead at 2 mfp (references: exact uncollided flux 0.00160306 /cm2 and NUREG/CR-5740 buildup 1.68; codes 0.00160268 / 0.0016006 and 1.666 / 1.667), every view and graph, CSV and report (the report lists only the values that apply).

### B9-8. Traps found

- **G4NDL is JEFF-3.3, not ENDF/B-VII.1** (Geant4 >= 10.6). The brief's premise was out of date.
- **geant4_pybind has no hadronic cross-section access:** `G4HadronicProcessStore` and `G4HadronicProcess` are not bound (processes come back as `G4VProcess`), and `G4EmCalculator.ComputeCrossSectionPerVolume` returns 0 for `hadElastic` / `neutronInelastic` / `nCaptureHP`. Geant4's neutron Sigma_t is therefore read from the G4NDL files, and checked against Geant4's own uncollided transmission (N1b-N4b, L2b).
- **`G4Element.GetRelativeAbundanceVector()` returns only its first value** in geant4_pybind (a `double*`); use `G4NistManager.GetIsotopeAbundance(Z, N)`.
- **`G4StepPoint.GetPhysicalVolume()` is not bound** (only `GetTouchable`, `GetMaterial`, ...): "inside the slab" is tested by material (the world is `G4_Galactic`).
- **`G4Neutron.Definition()` before the physics list is set aborts the run** (G4Exception PART002, "Access to G4ParticleTable ... before G4VUserPhysicsList is instantiated"): look definitions up after `SetUserInitialization(physics)`.
- **QGSP_BIC_HP kills neutrons older than 10 microseconds** (G4NeutronTrackingCut): the app's neutron list is built without it.
- **Positrons (above 1.022 MeV):** OpenMC's local deposition still turns each positron into two 0.511 MeV photons where it is born; the Geant4 scripts used to kill positrons with the electrons and lost those photons (2 MeV on 5 cm lead: total -2.8 %). Now the stacking action gives a new positron zero kinetic energy (geant4_pybind lets `ClassifyNewTrack` change the track), so Geant4 annihilates it at rest on the spot (L3: +0.04 %).
- **Geant4 does not make lead K x-rays by default:** the default 0.7 mm production cut is about 100 keV for photons in lead, above the 72-88 keV fluorescence lines, while OpenMC makes them; `/process/em/deexcitationIgnoreCut true` (photon slab and point source).
- **Geant4 HP is slow:** about 2.9 ms per 14.1 MeV neutron history in 10 cm of iron (8 steps). The study therefore has its own neutron history count (default 50,000). The precise uncollided checks stop each history at its first collision (0.23 ms per history), which cannot change whether it gets through uncollided.
- **Poisson errors on a transmitted fraction are wrong near 1:** Geant4's counts now carry per-history sums of squares (binomial for the uncollided count).
- **Photon data sets differ by up to 0.7 % at 1 MeV** (lead without coherent scattering, NUREG vs EPICS2014): 7 % in exp(-mu r) at 10 mean free paths; "exact" names its data set.
- **OpenMC's path tally over several cells:** the layers sit in one container cell filled with a universe, so one cell-filter bin collects a history's path in every layer (summing per-layer bins would give a wrong standard deviation).

### B9-9. Not done / limits

1. **Thermal neutrons are not modelled.** Both codes stop neutrons below 1 eV; neither has the water / polyethylene thermal-scattering data switched on. The neutron "total" is neutrons above 1 eV.
2. **The gamma rays neutrons make are not followed** (capture and inelastic gammas): the neutron study gives neutron transmission, not the full dose behind a neutron shield.
3. **Neutron energies other than 14.1 MeV are not benchmarked.** The study accepts 0.1 - 20 MeV (the HP models' range). At other energies the exact answer (ENDF/B-VIII.0) and the library difference (G4NDL files) are still computed for that energy; in resonance regions the two libraries can differ much more than at 14.1 MeV, and the tolerance follows the computed difference.
4. **Neutron shields: water, polyethylene, iron, lead only** (the benchmarked materials; aluminium is refused for neutrons).
5. **Point source: 1 MeV gamma rays in water, iron or lead only** (the published buildup factors gathered in 2b); no neutron point source.
6. **Bremsstrahlung is left out** (electrons deposit their energy where they are set free, in both codes). Whether NUREG/CR-5740's 1 MeV buildup factors include bremsstrahlung was not checked here; the lead comparisons in P3 are consistent within their tolerance.
7. **No published multi-layer benchmark** (2b: NOT FOUND). Layered slabs are verified by the exact uncollided answer and by the two codes' totals; the approximate multi-layer buildup rules of ANL-6000 (2b) are not used.
8. **Statistics at 7 and 10 mean free paths** are a few per cent even with 10^6 histories (lead at 10 mfp: about 10 %); the buildup checks there carry their 3-sigma term.
9. **Geant4's neutron cross sections are read from the G4NDL files**, not queried from Geant4 at run time (not bound in geant4_pybind); the Geant4 source (B9-1) and the Monte Carlo checks confirm the reading.
10. **Found, not B9:** `tests/gui_abuse_panels.py` fails on HEAD as well as here: the optimisation study's Material panel at its minimum (E 0.001 GPa shown with two decimals becomes 0, then a division by zero in its check) and the optics Lens panel (the lens table previews before the panel has its `custom` attribute). Fixed in a separate commit after B9.
