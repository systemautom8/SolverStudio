# Structural close-out benchmarks (research, source-checked)

Compiled 2026-12-10 for the SolverStudio close-out items B4, B12, B13, B16 and B17 (docs/plan_closeout_2026-12-10.md): harmonic, random and response-spectrum vibration, rotor dynamics, thermal contact conductance, membrane stresses in pressure-vessel heads, and an elastic-plastic large-deflection benchmark.

**Rules used in this file** (same as docs/research_benchmarks.md)
- Every number was read from the source URL given next to it, opened on 2026-12-10. Each page or PDF was downloaded with curl and its text extracted and grepped (pdftotext / PyMuPDF for PDFs). Equations that the sources print only as images were opened and read; such quotes are marked "(equation image)".
- Text in "double quotes" is quoted as the source writes it. The source's own typography is kept inside quotes (e.g. "10^6", "S4R5", "(SSRS)" [sic]).
- Values I computed myself are marked **(my calc)** and the formula is shown. They are consistency checks, never targets, unless the section says so.
- Anything that could not be confirmed from an opened source is marked **NOT CONFIRMED**.
- Only public pages and free PDFs were used. No web archives, caches or user-agent tricks were used, and no licensed standard or paywalled paper was downloaded. Sources that could not be read are listed in Appendix A.

The summary table requested is at the end (section 8).

---

## 1. Harmonic (frequency-response) vibration

### 1.1 RECOMMENDED: NAFEMS R0016 Test 5H, deep simply supported beam, harmonic forced vibration

**Sources**
- Abaqus Benchmarks Guide 4.5.2 "Test 5H": https://ceae-server.colorado.edu/v2016/books/bmk/ch04s05anf27.html
- Geometry and material (Test 5, frequency extraction): https://ceae-server.colorado.edu/v2016/books/bmk/ch04s05anf26.html (figure https://ceae-server.colorado.edu/v2016/books/bmk/graphics/bmkfv5.png)
- Input deck, B32 direct solution: https://ceae-server.colorado.edu/v2016/books/eif/nfh5x32x.inp
- Altair OptiStruct OS-V 0300 (Test 5H): https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_5h_r.htm
- Original: "This is a test recommended by the National Agency for Finite Element Methods and Standards (U.K.): Test 5H from NAFEMS “Selected Benchmarks for Forced Vibration,” R0016, March 1993." (Abaqus). Altair: "NAFEMS R0016 - Selected Benchmarks for Forced Vibration, J Maguire, D J, Dawswell, L Gould 1989".

**Definition**
- Geometry: the figure gives span "10.0 m" and a square section "2.0 m" x "2.0 m". The deck confirms it: nodes "1, 0." and "11, 10.", "*BEAM SECTION,SECT=RECT,MATERIAL=MAT,ELSET=ALLE" with "2.0,2.0".
- Material: "Young's modulus = 200 GPa, Poisson's ratio = 0.3, density = 8000 kg/m^3."
- Supports (equation images): "ux = uy = uz = φx = 0 at A, uy = uz = 0 at B." Deck: "*BOUNDARY" / "1, 1,4" / "11, 2,3".
- Load: "Steady-state harmonic." F = F0 sin(ωt) (equation image), "F0 = 1 MN/m over whole length of beam.", ω = 2πf, "f = 40 to 45 Hz". Deck: "ALLE,PY,1.E6".
- Damping: "ζ = 2%". The direct-integration deck uses Rayleigh damping instead: "*DAMPING,ALPHA=5.36,BETA=7.46E-5". Altair: "For modal analysis solution, a damping ratio of 0.02 is applied in all 16 modes and for direct solution, Rayleigh damping factor α_1 = 5.36 and α_2 = 7.46×10^-5 are given."
  - Check (my calc): ζ = α/(2ω) + βω/2 at ω = 2π·42.65 = 267.98 rad/s gives 0.0100 + 0.0100 = 0.0200.
- Response: "uy and extreme fiber bending stress." Both are read at midspan (deck "*NSET,NSET=NMID" "6," = x = 5 m).

**Targets** (Abaqus Table 4.5.2-1; Altair prints the same row)

| Quantity | Reference |
|---|---|
| Peak displacement (mm) | **13.45** |
| Peak stress (N/mm^2) | **241.9** |
| Frequency (Hz) | **42.65** |

NAFEMS Test 5 free-vibration frequencies (Abaqus 4.5.1, "NAFEMS reference result", Hz): 42.650 (modes 1, 2), 71.200 (3), 125.00 (4), 148.15 (5, 6), 213.61 (7), 283.47 (8, 9).

**Published code results** (peak displacement mm / peak stress N/mm^2 / frequency Hz)

| Code / element | Result |
|---|---|
| Abaqus B32, modal | 13.48 (0.22%) / 238.6 (–1.36%) / 42.70 (0.12%) |
| Abaqus B32, direct | 13.98 (3.94%) / 249.25 (3.04%) / 42.63 (–0.05%) |
| Abaqus B23 (Euler-Bernoulli cubic), direct | 12.19 (–9.37%) / 243.46 (0.64%) / 45.33 (6.28%) |
| Abaqus C3D20, direct | 13.38 (–0.52%) / 242.62 (0.30%) / 42.65 (0%) |
| Abaqus C3D8I, direct | 13.00 (–3.34%) / 235.82 (–2.51%) / 42.65 (0%) |
| Abaqus C3D10, direct | 13.13 (–2.38%) / 243.66 (0.73%) / 42.75 (0.23%) |
| Abaqus C3D8R, direct | 14.62 (8.70%) / 209.11 (–13.56%) / 41.02 (–3.82%) |
| Altair PBEAML (Timoshenko), modal | 13.56 / 238.61 / 43.16 |
| Altair PBEAM ("Engineer's beam"), modal | 12.3 / 238.89 / 45.34 |

**Closed-form checks (my calc)**, modal superposition with 2 % damping in every mode, at the first natural frequency.
- Timoshenko beam:
  - Each harmonic sin(nπx/L) gives a 2x2 (w, ψ) eigenproblem. Rotary inertia is included.
  - With shear coefficient κ = 0.85 (≈ 10(1+ν)/(12+11ν) = 0.8497): f1 = 42.645 Hz, |w(L/2)| = 13.487 mm, σ = 242.51 N/mm^2. These are +0.27 % and +0.25 % from the targets.
  - With κ = 5/6: 42.609 Hz, 13.511 mm, 242.52 N/mm^2.
- Pure Euler-Bernoulli beam (formulas in 1.5): f1 = 45.345 Hz, 12.254 mm, 241.89 N/mm^2. This matches Abaqus B23 (12.19 mm, 45.33 Hz) and Altair PBEAM (12.3 mm, 45.34 Hz).
- The target is the transverse-shear (deep-beam) answer.
- Consistency (my calc): the 5R targets in 2.1 are the squares of these numbers: 13.45² = 180.9 mm²/Hz and 241.9² = 58,516 (N/mm²)²/Hz.

**Test notes**
- An Euler-Bernoulli beam element cannot reach 42.65 Hz or 13.45 mm; it gives 45.3 Hz and 12.25 mm. Use Timoshenko beams or solids for this target. For an Euler-Bernoulli code, use the closed form (my calc) instead.
- Sweep 40-45 Hz with a fine step around 42.65 Hz: at 2 % damping the half-power bandwidth is only 2ζf = 1.7 Hz.
- Note: the Altair 5H page says "f = 0 to 4.16 Hz", which is copied from 13H; Abaqus gives 40 to 45 Hz.

### 1.2 NAFEMS R0016 Test 13H, simply supported thin square plate, harmonic

**Sources**
- Abaqus 4.5.6 "Test 13H": https://ceae-server.colorado.edu/v2016/books/bmk/ch04s05anf31.html ; Test 13 definition: https://ceae-server.colorado.edu/v2016/books/bmk/ch04s05anf30.html ; deck https://ceae-server.colorado.edu/v2016/books/eif/nfh13f4x.inp
- Altair OS-V 0340: https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_13h_r.htm
- Altair SimSolid SS-V 6000: https://help.altair.com/ss/en_us/topics/simsolid/verification%20manual/transient_dynamic_test_problem_vd01_r.htm

**Definition**
- Plate: "Plate thickness = 0.05 m." The deck corners are "1, 0.", "9, 10.", "81, 0., 10.", "89, 10.,10.", so the plate is 10 x 10 m. SimSolid: "A simply supported thin square plate 10 x 10 x 0.05 m is subject to uniform pressure P=100 Pa". The Abaqus figure is labelled "5.0 m" per side, which conflicts with the 10 m deck, the BC text and the frequencies; use 10 m.
- Material: as Test 5.
- BCs (equation images): "ux = uy = φz = 0 at all nodes. uz = 0 along all four edges. φx = 0 along edges x = 0 and x = 10, φy = 0 along edges y = 0 and y = 10."
- Load: "F0 = 100 N/m^2 over whole plate.", "f = 0 to 4.16 Hz", "ζ = 2%". The direct deck uses "*DAMPING,ALPHA=0.299,BETA=1.339E-3", which is 0.0200 at 2.377 Hz (my calc).
- Response: "uz and σ11 at center of plate."
- NAFEMS frequencies (Hz): 2.377 (1), 5.942 (2, 3), 9.507 (4), 11.884 (5, 6), 15.449 (7, 8).

**Targets**
- Abaqus and Altair, "Reference solution": peak displacement **45.42 mm**, peak stress **30.03 N/mm^2**, frequency **2.377 Hz**.
- **Conflict on the stress target.** SimSolid prints "45.42 | 35.08 | Reference^1, thin plate model".
  - The 13R target 1025.44 (N/mm²)²/Hz (section 2.2) implies √1025.44 = 32.02 N/mm^2 (my calc).
  - Kirchhoff modal sum (my calc), Σ over odd (m, n) up to 99, 2 % damping, at f11: f11 = 2.3767 Hz, |w| = 45.434 mm, σx = 6Mx/t² = 32.03 N/mm^2. Mode (1,1) alone gives 45.434 mm and 32.030 N/mm^2.
  - So the displacement target is solid. The stress target is 30.03, 32.02 or 35.08 depending on the source: NOT CONFIRMED. Use 45.42 mm as the pass/fail number and the closed form 32.03 N/mm^2 as an information check.
- Published results (mm / N/mm^2 / Hz):
  - Abaqus modal S4R5: 45.42 (0.00%) / 30.41 (1.27%) / 2.407 (1.26%)
  - Abaqus modal S8R5: 45.50 (0.18%) / 35.12 (16.95%) / 2.377 (0.00%)
  - Abaqus direct S4R: 45.38 (–0.09%) / 30.37 (1.13%) / 2.405 (1.18%)
  - Altair first-order modal: 45.45 / 30.98 / 2.345
  - SimSolid (solid model): 45.34 / 31.86

### 1.3 NAFEMS R0016 Test 21H, simply supported thick square plate, harmonic

**Sources**
- Abaqus 4.5.10: https://ceae-server.colorado.edu/v2016/books/bmk/ch04s05anf35.html ; Test 21: https://ceae-server.colorado.edu/v2016/books/bmk/ch04s05anf34.html ; deck https://ceae-server.colorado.edu/v2016/books/eif/nfh21f4x.inp
- Altair OS-V 0370: https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_21h_r.htm

**Definition**
- Plate 10 x 10 m, thickness 1.0 m. The Abaqus Test 21 page says "Plate thickness = 0.05 m.", which is a copy error: its own deck has "*SHELL SECTION ..." "1.0,", and Altair says "square plate of thickness 1.0 m".
- BCs, material and ζ = 2 % as 13H.
- Load: "1 MN/m^2 over whole plate.", "0 to 78.17 Hz". Direct deck: "*DAMPING,ALPHA=5.772, BETA=6.929E-5".
- NAFEMS frequencies (Hz): 45.897, 109.41 (2, 3), 167.89, 204.51 (5, 6), 256.50 (7, 8).

**Targets**: "Reference solution | 58.33 | 800.8 | 45.90", i.e. peak displacement **58.33 mm**, peak stress **800.8 N/mm^2**, frequency **45.90 Hz** (Abaqus and Altair).

**Published results**
- Abaqus modal S4: 59.54 (2.03%) / 784.01 (–2.09%) / 46.67 (1.68%)
- Abaqus modal S8R: 59.94 (2.76%) / 880.1 (9.90%) / 45.94 (0.09%)
- Abaqus direct S4: 60.77 (4.18%) / 800.3 (–0.06%) / 46.76 (1.87%)
- Altair first-order modal: 60.05 / 774.54 / 45.59
- Ansys VM203 (section 2.2): peak deflection PSD 3595 mm²/Hz, so √3595 = 59.96 mm (my calc).

**Closed-form check (my calc)**: Mindlin plate, hard simple support, rotary inertia, 2 % damping in all modes.
- κ = 5/6: f11 = 45.911 Hz, |w| = 59.994 mm, σ = 801.4 N/mm^2.
- κ = π²/12: 45.895 Hz, 60.037 mm, 801.4 N/mm^2.
- Kirchhoff: 47.148 Hz, 56.792 mm, 800.7 N/mm^2.
- The NAFEMS displacement (58.33) lies between plate theories, about 2.8 % below Mindlin and all shell codes. The stress (800.8) agrees with both to 0.1 %.
- Test note: use the 21H displacement with a ≥ 4 % band (or test against the Mindlin value 59.99 mm), and the stress at 1-2 %.

### 1.4 Closed-form SDOF with viscous damping (formula source) and Ansys VM86 / VM87

**Formula source**: MIT OpenCourseWare 2.003J/1.053J Dynamics and Control I, Spring 2007, Lecture 21 (Peacock and Hadjiconstantinou): https://live.ocw.mit.edu/courses/2-003j-dynamics-and-control-i-spring-2007/37024ed53f13e1710f2c5d193be95774_lec21.pdf
- "mẍ + cẋ + kx = F(t)".
- "mẍ + cẋ + kx = F0 cos Ωt" (eq. 4).
- Boxed result (equation image, p. 4): X = (F0/k) · 1 / sqrt[(1 − ω²/ωn²)² + (2ζ ω/ωn)²].
- Phase (equation image, p. 5): tan φ = 2ζ(ω/ωn) / (1 − ω²/ωn²).
- At ω = ωn: |X| = (F0/k)/(2ζ).

**Ansys VM86 "Harmonic Response of a Dynamic System"**: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM86.html
- Reference: "W. T. Thomson, Vibration Theory and Applications, 2nd Printing, Prentice-Hall, Inc., Englewood Cliffs, NJ, 1965, pg. 56, ex. 3.1-2."
- Inputs: "W = 193 lb", "k = 200 lb/in", "c = 6 lb-sec/in", "g = 386 in/sec^2", "F_1 = 10 lb".
- "The mass of the machine is m = W/g = 0.5 lb-sec^2/in. Hence the frequency of the disturbing force (f) becomes f = f_n = sqrt(k/m)/2π = 3.1831 Hz."
- **Targets**: "A_o, in | 0.0833 | 0.0833 | 1.000" and "angle, deg | -90.0 | -90.0 | 1.000".
- Check (my calc): ωn = 20 rad/s, ζ = c/(2√(km)) = 0.30, X = F/(cωn) = 10/120 = 0.08333 in, φ = −90°.

**Ansys VM87 "Equivalent Structural Damping"** (same system with structural damping): https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM87.html
- "The structural damping factor is γ = 2 ξ ω/ω_n ... γ = c/(m ω_n) = 6/(0.5 x 20) = 0.6 since ω = ω_n. The frequency-dependent multiplier β is calculated as β = 2 ξ/ω_n = γ/ω = 0.6/20 = 0.03 seconds."
- Targets: "Amp, in | 0.083333" and "angle, deg | -90.000".

Also found: Ansys VM90, an undamped 2-DOF (m1 = m2 = 0.5 lb-sec²/in, k1 = k2 = kc = 200 lb/in, F1 = 200 lb). Targets are X1 = 0.82272 in at 1.5 Hz, X2 = 1.2153 in at 4.0 Hz, etc. https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM90.html

### 1.5 Simply supported Euler-Bernoulli beam with modal damping (formula source)

**Source**: MIT OpenCourseWare 16.20 Structural Mechanics, Fall 2002, Unit 23 (P. A. Lagace): https://ocw.mit.edu/courses/16-20-structural-mechanics-fall-2002/a54c949236d9ff27622af1c2c13c4d2e_unit23.pdf

Quoted from equation images:
- p. 9: "ωr = r²π² sqrt(EI/(m l⁴)) <-- natural frequency"
- p. 10: "w(x) = φr = sin(rπx/l) <-- mode shape (normal mode)"
- eq. 23-12: "Mr ξ̈r + Mr ωr² ξr = Ξr", with "Mr = ∫0^l m φr² dx - Generalized mass of rth mode" and "Ξr = ∫0^l φr pz(x, t) dx - Generalized force of rth mode"
- p. 17, point force F(t) = Fo sin Ωt at xA: "ξr(t) = φr(xA) Fo / (Mr ωr² (1 − Ω²/ωr²)) sin Ωt", "for steady state response (Again, initial transient of sin ωrt dies out due to damping)"

**Modal damping (my combination of the two cited results).** Adding 2ζr ωr ξ̇r to eq. 23-12 and using the 1.4 SDOF result gives, per mode:
- |ξr| = [Ξr/(Mr ωr²)] / sqrt[(1 − Ω²/ωr²)² + (2ζr Ω/ωr)²]
- phase tan φr = 2ζr(Ω/ωr)/(1 − Ω²/ωr²)
- Mr = mL/2
- Uniform load p0: Ξr = 2p0L/(rπ) for odd r and 0 for even r. Point load: Ξr = Fo sin(rπxA/L).
- Response: w(x) = Σ ξr sin(rπx/L) (complex sum).
- Bending stress: σ(x) = E c Σ ξr (rπ/L)² sin(rπx/L).
- At Ω = ω1 the first term is |w(L/2)| ≈ 4p0L⁴/(π⁵EI) / (2ζ1).
- Numbers (my calc), 5H inputs, Euler-Bernoulli: f1 = 45.345 Hz; first term 12.25 mm; full sum 12.254 mm; σ = 241.89 N/mm^2. Abaqus B23 gives 12.19 mm / 243.46 / 45.33 Hz.

### 1.6 Exact 3-DOF steady state with modal damping: Abaqus Benchmarks 1.4.9 "Linear analysis of a rod under dynamic loading"

**Source**: https://ceae-server.colorado.edu/v2016/books/bmk/ch01s04ach45.html ; deck https://ceae-server.colorado.edu/v2016/books/eif/rodlindynamic_ssdyn_subeigen.inp

This one small model has exact answers for harmonic (here), response-spectrum (3.1) and random (2.5) analysis.

**Definition**
- "The model consists of three truss elements of type T3D2 located along the x-axis, with the y- and z-displacement components restrained, so the problem is one-dimensional. The x-displacement at node 1 is also restrained, leaving three active degrees of freedom. The structure has a total length of 30, cross-sectional area of 2, density of 1/90, and Young's modulus of 5. (All values are given in consistent units.)"
- "The mass matrix of element type T3D2 is lumped".
- Load: "where [F0] = 5, is applied to node 4 in the x-direction" (deck "*CLOAD" "4,1,5.").
- Damping: "the damping value is defined to be 10% of critical damping in each mode."

**Modes** (displacement normalisation, nodes 1-4)
- Mode 1: "1 | 1.2058 | 0.1748 | 0 | 0.5 | 0.866 | 1.0"
- Mode 2: "2 | 9.0 | 0.4775 | 0 | 1.0 | 0 | –1.0"
- Mode 3: "3 | 16.794 | 0.6522 | 0 | 0.5 | –0.866 | 1.0"
- Participation factor / generalized mass / effective mass: "1 | 1.244 | 0.333 | 0.5158", "2 | 0.333 | 0.333 | 0.0370", "3 | 0.0893 | 0.333 | 0.00266".

**Targets**: modal amplitude |ξi|, phase in degrees

| Forcing frequency | Mode 1 | Mode 2 | Mode 3 |
|---|---|---|---|
| 0.01 | 12.48, –0.66 | 1.667, 179.8 | 0.8934, –0.1757 |
| 0.175 | 62.2, –90.0 | 1.918, 175.2 | 0.9607, –3.304 |
| 0.477 | 1.918, –175.2 | 8.333, 90.0 | 1.835, –17.51 |

Element 1 stress / strain / reaction amplitude:
- 0.01: "2.51 | 0.5019 | 5.019"
- 0.175: "15.50 | 3.10 | 31.00"
- 0.477: "3.988 | 0.7977 | 7.977"
- "the stress in element 1 at a forcing frequency of 0.477 cycles/time has an amplitude of 3.988 and a phase angle of 90.58° with respect to the forcing function."

**Check (my calc)**: element mass ρA·le = (1/90)(2)(10) = 2/9, lumped as M = diag(2/9, 2/9, 1/9) (nodes 2, 3, 4). K = (EA/le)[[2,−1,0],[−1,2,−1],[0,−1,1]] with EA/le = 5·2/10 = 1.
- This reproduces the eigenvalues 1.2058 / 9.0 / 16.794, the participation factors 1.244 / 0.3333 / 0.0893 and the effective masses.
- Steady state:
  - 0.01: 12.48 (−0.66°), 1.667 (179.76°), 0.8934 (−0.18°)
  - 0.477: 1.922 / 8.341 / 1.832
  - At exactly f1 = 0.17477 the mode-1 amplitude is 62.2 and −90°. At 0.1750 it is 62.11 and −90.77°, so the printed "0.175" row is at f1.

---

## 2. Random vibration (PSD)

### 2.1 RECOMMENDED: NAFEMS R0016 Test 5R, deep simply supported beam (Ansys VM19, Abaqus, Altair)

**Sources**
- Ansys MAPDL VM19 "Random Vibration Analysis of a Deep Simply-Supported Beam": https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM19.html (listing Hlp_V_VM19TXT.html)
- Abaqus 4.5.4: https://ceae-server.colorado.edu/v2016/books/bmk/ch04s05anf29.html ; deck https://ceae-server.colorado.edu/v2016/books/eif/nfr5x32x.inp
- Altair OS-V 0390: https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_5r_r.htm
- Original: Ansys "NAFEMS, Selected Benchmarks for Forced Vibration, Report prepared by W. S. Atking Engineering Sciences, April 1989, Test 5R."; Abaqus "R0016, September 1993".

**Definition**
- Same beam as 5H: 10 m, 2 x 2 m, E 200 GPa, ν 0.3, ρ 8000, simply supported.
- Abaqus: "Uniform force of 1.E6 N/m applied to all elements with unit white noise power spectral density in the frequency region between 0 Hz and 1000 Hz, using the fully correlated type of random loading." "16 modes with direct damping. ζ = 2%." "Peak PSD of displacement and stress."
- Ansys: "PSD = (10^6 N/m)^2 /Hz", "Damping δ = 2%", "A frequency range of .1 Hz to 70 Hz was used as an approximation of the white noise PSD forcing function frequency."

**Targets** (midspan)

| Quantity | Target | Ansys VM19 (ratio) | Abaqus B32 | Altair |
|---|---|---|---|---|
| Modal frequency (Hz) | 42.65 | 42.63 (1.00) | - | - |
| Frequency of peak PSD (Hz) | 42.66 (Ansys) / 42.65 (Abaqus) | 42.63 (1.00) | 42.66 (0.12%) | ref 42.65 |
| Peak displacement PSD (mm²/Hz) | **180.90** | 179.18 (0.99) | 181.75 (0.47%) | ref 180.90 |
| Peak stress PSD ((N/mm²)²/Hz) | **58515.60** (Ansys) / 58516 (Abaqus) | 57848.39 (0.99) | 56926 (–2.72%) | ref 58516 |

Altair Timoshenko (HOE) modal: 183.93 / 56973.24 / 43.16. Altair Euler-Bernoulli (LOE) modal: 151.4 / 57105.24 / 45.34.

**Check (my calc)**: the load is fully correlated, so the response PSD at frequency f is |H(f)|² x 1 /Hz, where H(f) is the 5H response to the 1 MN/m amplitude. The peak PSD therefore equals the square of the 5H peak: 13.45² = 180.90 and 241.9² = 58,516. The Timoshenko closed form gives 181.9 mm²/Hz and 58,813 (N/mm²)²/Hz (κ = 0.85).

### 2.2 NAFEMS R0016 Tests 13R and 21R (plates); Ansys VM203

**Sources**
- Abaqus 4.5.8 (13R): https://ceae-server.colorado.edu/v2016/books/bmk/ch04s05anf33.html
- Abaqus 4.5.12 (21R): https://ceae-server.colorado.edu/v2016/books/bmk/ch04s05anf37.html
- Altair OS-V 0396 / 0395: https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_13r_r.htm , https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_21r_r.htm
- Ansys VM203 "Dynamic Load Effect on Supported Thick Plate" (Test 21R): https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM203.html

**13R**
- Plates as 13H. "Uniform pressure of 1.0 applied to all elements, with white noise power spectral density of 10000 Pa^2/Hz in the frequency region between 0 Hz and 1000 Hz, using the fully correlated type of random loading." 2 % in 16 modes. Response "at center of plate".
- **Targets**: "Reference solution | 2063.20 | 1025.44 | 2.377", i.e. **2063.20 mm²/Hz**, **1025.44 (N/mm²)²/Hz**, 2.377 Hz.
- Abaqus S8R5 (8 x 8): 2064.9 (0.08%) / 1011.33 (–1.38%) / 2.3767. Abaqus S4 (8 x 8): 2028.6 (–1.68%) / 981.39 (–4.30%) / 2.417.
- Check (my calc): Kirchhoff 45.434² = 2064.2 and 32.03² = 1025.8.

**21R**
- Plates as 21H. "white noise power spectral density of 1.E12 Pa^2/Hz". Ansys: "PSD = (10^6 N/m^2)^2 /Hz", "Damping δ = 2%".
- **Targets**: "Reference solution | 3401.81 | 641200 | 45.90".
- Abaqus S4: 3546.78 (4.26%) / 614460 (–4.17%) / 46.65.
- Ansys VM203 SHELL281: "Peak Deflection PSD (mm^2/Hz) | 3402 | 3595 [2] | 1.057", frequency 45.9 vs 45.96.
- VM203: "The peak one-sigma standard deviation from spectrum analysis is 101.7 mm. No closed-form solution is available from the reference for this entity." The 101.7 mm is an Ansys result, not a target.
- Check (my calc): Mindlin 59.99² = 3599 mm²/Hz, so the same ~3 % offset as 21H applies.

### 2.3 Base-excited 2-DOF with RMS targets: Ansys VM68 "PSD Response of a Two DOF Spring-mass System"

**Source**: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM68.html ; listing https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM68TXT.html (reference "R. K. Vierck, Vibration Analysis, 2nd Edition, Harper & Row Publishers, New York, NY, 1979, sec. 7-2, 7-14.")

**Definition**
- "k_1 = 42832 lb/in", "k_2 = 32416 lb/in", "m_1 = 0.5 lb-sec^2/in", "m_2 = 1.0 lb-sec^2/in".
- Topology from the listing: base node 1 - k1 - m1 (node 2) - k2 - m2 (node 3) ("R,1,42832.,,0.50", "R,2,32416.,,1.0", "E,2,1", "E,3,2").
- "The load is applied at node 1 to simulate base excitation." "A 2% constant modal damping is assumed."
- Listing: "PSDUNIT,1,ACCG ! USE G**2/HZ FOR PSD AND DIMENSION IN INCHES", "PSDFRQ,1,1,10.0,100.0 ! FREQUENCY RANGE OF 10 TO 100 HERTZ", "PSDVAL,1,.1,.1 ! WHITE NOISE PSD, VALUES IN G**2/HZ", "PSDRES,ACEL,REL ! CALCULATE RELATIVE ACCELERATION SOLUTIONS", "LCFACT,ALL,(1/386.4) ! CONVERT ACCEL. RESULT TO G".
- So the base acceleration PSD is 0.1 g²/Hz from 10 to 100 Hz, and the output is the 1σ relative acceleration in g.

**Targets**
- "f_1 , Hz | 20.57 | 20.572 | 1.000", "f_2 , Hz | 64.88 | 64.885 | 1.000"
- "Mass 1 - 1 stress Std. dev. | 9.059[1] | 9.059 | 1.000" and "Mass 2 - 1 stress Std. dev. | 10.63[1] | 10.63 | 1.000" (1σ, g)
- Footnote: "Numerical solution with a uniform frequency spacing equal to 0.001 Hz in the frequency range of 10 to 100 Hz"

**Check (my calc)**: f = 20.572 / 64.885 Hz. Integrating |H_rel,acc|² x 0.1 over 10-100 Hz gives 9.059 g (mass 1) and 10.633 g (mass 2).

### 2.4 Miles' equation (SDOF, white-noise base acceleration)

**Sources**
- NASA GSFC FEMCI workshop poster "Miles' Equation" (Ryan Simmons, Scott Gordon, Bob Coladonato, NASA Goddard Space Flight Center, May 2001). Copy read at https://www.vibrationdata.com/tutorials/Simmons_MilesEquation.pdf. The original femci.gsfc.nasa.gov URL now redirects to a NASA landing page.
- T. Irvine, "Derivation of Miles Equation, Revision D", July 24, 2008: https://www.vibrationdata.com/tutorials/Miles.pdf
- Original reference (cited on the poster, not opened): "John W. Miles, On Structural Fatigue Under Random Loading, Journal of the Aeronautical Sciences, pg. 753, November, 1954."

**Formulas** (equation images)
- Poster: "GRMS = sqrt( (π/2) fn Q [ASDinput] )", with "fn = natural frequency", "Q = 1/(2ζ) = transmissibility at fn (ζ is the critical damping ratio)", "ASDinput = input Acceleration Spectral Density at fn in g²/Hz".
- Poster, displacement: "YRMS = sqrt( Q [ASDinput] / (32 π³ (fn)³) )". This is relative displacement in g-units; multiply by g (my reading).
- Poster: "Miles' Equation is derived using a single degree of freedom (SDOF) system (lightly damped), consisting of a mass, spring and damper, that is excited by a constant-level "white noise" random vibration input from 0 Hz to infinity."
- Irvine, exact for white noise with absolute acceleration, eq. (134): "ẍGRMS(fn, ξ) = sqrt( A fn π (1 + 4ξ²) / (4ξ) )". Eq. (135): "For ξ ≤ 0.10, (1 + 4ξ²) ≈ 1". Eq. (138): "ẍGRMS(fn, Q) = sqrt( (π/2) fn Q A )".
- Irvine warns: "Note that equation (140), the Miles equation, may lead to error, particularly if the acceleration power spectral density function has significant variation with frequency."

**Worked numbers (my calc)**, no published flat-input example was found: fn = 100 Hz, Q = 10, A = 0.04 g²/Hz.
- GRMS = sqrt(π/2 · 100 · 10 · 0.04) = 7.927 g.
- With the exact (1 + 4ζ²) factor: 7.966 g.
- Relative displacement RMS = sqrt(Q·A/(32π³fn³))·g = 0.1969 mm.
- The poster's shaped-input example (published, graph labels): "Input Spectrum (25.4 Grms)", "SDOF Response (39.7 Grms)", "Miles' Assumption (31.8 Grms)" for "Fn=200, Q=20". The shaped spectrum itself is only in the plot (NOT CONFIRMED as numbers).

Test note: for a code check, use the exact eq. (134) or a direct integration of |H|²·A. Miles is a lightly-damped approximation (0.5 % low at ζ = 5 %).

### 2.5 Exact random response with uncorrelated nodal loads: Abaqus 1.4.9 rod (see 1.6)

**Source**: https://ceae-server.colorado.edu/v2016/books/bmk/ch01s04ach45.html ; deck https://ceae-server.colorado.edu/v2016/books/eif/rodlindynamic_random_subeigen.inp

**Definition**
- "The case we consider is uncorrelated white noise applied to all nodes."
- Deck: "*PSD-DEFINITION,NAME=WHITE,TYPE=FORCE" "1.0,0.0,0.0" "1.0,0.0,1.0"; "*CLOAD,LOAD CASE=1" " 2,1,10." " 3,1,10." " 4,1,5."; "*modal damping, structural" " 1,3,0.01"; "*CORRELATION,PSD=WHITE,TYPE=UNCORRELATED"; "*RANDOM RESPONSE" "0.1,1.,40,3,0".
- So the force PSDs are 100, 100 and 25 per Hz at nodes 2, 3 and 4, uncorrelated, with 1 % structural damping.

**Targets**: PSD at 0.1 cycles/time

| Node | Displacement | Velocity | Acceleration |
|---|---|---|---|
| 2 | 469.1 | 185.2 | 73.12 |
| 3 | 1311. | 517.6 | 204.3 |
| 4 | 1628. | 642.7 | 253.7 |

RMS "at 1 Hz":

| Node | Displacement | Velocity | Acceleration |
|---|---|---|---|
| 2 | 81.51 | 134.0 | 353.7 |
| 3 | 129.3 | 158.0 | 334.2 |
| 4 | 152.9 | 207.4 | 485.6 |

**Check (my calc)**: modal FRF with complex stiffness ωi²(1 + 0.01i).
- PSD at 0.1: 469.1 / 1311.1 / 1628.0 (displacement), 185.2 / 517.6 / 642.7 (velocity), 73.12 / 204.34 / 253.73 (acceleration). This is exact.
- RMS by adaptive integration over 0.1-1 Hz: 80.16 / 127.12 / 150.31, 1.7 % below Abaqus. The difference is probably Abaqus integrating over its own 40-point biased frequency grid (NOT CONFIRMED). Use the PSD values as the tight check.

---

## 3. Shock / response spectrum analysis with mode combination

### 3.1 RECOMMENDED: Abaqus 1.4.9 rod, displacement spectrum, ABS and SRSS (exact), plus CQC (my calc)

**Source**: https://ceae-server.colorado.edu/v2016/books/bmk/ch01s04ach45.html ; deck https://ceae-server.colorado.edu/v2016/books/eif/rodlindynamic_respspec_subeigen.inp. The model and modes are in 1.6.

**Spectrum**
- Deck: "*SPECTRUM,TYPE=DISPLACEMENT,NAME=TEST" " 0,    0, 0.0" " 2, 0.01, 0.0" " 2, 1000, 0.0" " 0,    0, 0.1" " 1, 0.01, 0.1" " 1, 1000, 0.1". That is S_d = 2 at 0 % damping and 1 at 10 % damping, flat over 0.01-1000 Hz.
- "*modal damping, modal=direct" " 1,3,0.02"; "*RESPONSE SPECTRUM,SUM=ABS,COMP=ALGEBRAIC" (second step SUM=SRSS); excitation "TEST,1.,0.,0.,1." (x-direction).
- Page: "In this example 2% of critical damping is used so that the logarithmic interpolation gives a magnitude of 1.7411 for the maximum displacement for each mode."
- Check (my calc): ln S linear in ζ, so S = 2^(1 − 0.02/0.1) = 2^0.8 = 1.74110.

**Targets**: nodal displacements; the page's "SRSS" column header is printed "(SSRS)"

| Node | ABS | SRSS | CQC, ζ = 2 % (my calc) |
|---|---|---|---|
| 1 | 0.0 | 0.0 | 0 |
| 2 | **1.741** | **1.231** | 1.2324 |
| 3 | **2.010** | **1.881** | 1.8805 |
| 4 | **2.902** | **2.248** | 2.2465 |

**Check (my calc)**: u_k,i = φ_ki Γi S_d with Γ = 1.244, 0.3333, 0.0893.
- ABS = Σ|u_k,i|: 1.7411 / 2.0105 / 2.9018.
- SRSS: 1.2311 / 1.8806 / 2.2478.
- CQC uses Wilson eq. 15.10 (3.3): ρ12 = 0.00129, ρ13 = 0.00065, ρ23 = 0.01586.
- The page states: "the complete quadratic combination response will differ only by a small amount from SRSS (because of very small cross-correlation factors between the modes)".

### 3.2 Biggs simply supported beam under support motion (Ansys VM70, Abaqus 1.4.8, Altair OS-V 0600)

**Sources**
- Ansys VM70 "Seismic Response of a Beam Structure": https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM70.html (reference "J. M. Biggs, Introduction to Structural Dynamics, McGraw-Hill Book Co., Inc., New York, NY, 1964, pg. 262, article 6.4.")
- Abaqus 1.4.8: https://ceae-server.colorado.edu/v2016/books/bmk/ch01s04ach44.html
- Altair: https://help.altair.com/hwsolvers/os/topics/solvers/os/simply_supported_beam_verification_r.htm

**Definition**
- Ansys: "E = 30 x 10^6 psi", "m = 0.2 lb-sec^2/in^2", "I = (1000/3) in^4", "A = 273.9726 in^2", "h = 14 in". The length is ℓ = 240 in (equation image; my calc f1 below confirms 240 in).
- Spectrum: "Frequency, Hz Displacement, in / 0.1 0.44 / 10.0 0.44". Both supports move vertically.
- Abaqus: "rectangular cross-section of width 37 mm (1.458 in) and depth 355.6 mm (14 in). The mass density of the beam is 1.0473 × 10^5 kg/m^3 (0.0098 lb-s^2/in^4)." "Zero damping is specified for the problem."
- Abaqus uses a spectrum computed from a ramped base acceleration. Its displacement value at "6.098" Hz is ".4316" in.

**Targets**
- Ansys: "f, Hz | 6.0979 | 6.09594 | 1.000", "Deflection, in | 0.56000 | 0.56016 | 1.000", "Stress_max, psi | 20158. | 20399.01587 | 1.012".
- Abaqus: "Biggs (1964) calculates the exact natural frequency of the first mode as 6.1 Hz, with a modal participation factor of 1.27324."
- Biggs row in Abaqus: midspan displacement "14.2" mm "(.56)" in, stress "140.4" MPa "(20,100)" psi, moment "5.479 × 10^3" N-m "(9.595 × 10^5)" lb-in, curvature "3.778 × 10^–3" rad/m.
- Abaqus B23 with the displacement spectrum: 14.0 mm (.549 in), moment 5.420 × 10^3 N-m.
- Altair CBEAM: "0.55 | 19520.38 | 929716.81".

**Check (my calc)**
- f1 = (π/L)²·sqrt(EI/m)/2π = 6.0979 Hz.
- Γ1 = 4/π = 1.27324.
- δ = Γ1·S_d = 1.27324 x 0.44 = 0.5602 in, σ = EI(π/L)²δ·(h/2)/I = 20,159 psi.
- Abaqus's 0.549 in = 1.27324 x 0.4316.
- One mode carries the answer here (mode 2 is antisymmetric), so this case checks the spectrum lookup and participation factor, not the combination rule.

### 3.3 CQC cross-modal coefficients with published values: E. L. Wilson, Static and Dynamic Analysis of Structures, Chapter 15

**Source**: https://edwilson.org/bookshelf/2005/2005%20Chapter%2015%20MODIFIED%202014.pdf (reached through the author's link https://edwilson.neocities.org/bookshelf/2005/2005%20Chapter%2015%20MODIFIED%202014.pdf; the book is posted free by the author)

**Formulas** (equation images; my transcription checked against the rendered page)
- Eq. 15.9: "F = sqrt( Σn Σm fn ρnm fm )"
- Eq. 15.10: "ρnm = 8ζ²(1 + r) r^(3/2) / [ (1 − r²)² + 4ζ² r (1 + r)² ]", "where r = ωn / ωm and must be equal to or less than 1.0. It is important to note that the cross-modal coefficient array is symmetric and all terms are positive."
- Reference [1]: "Wilson, E. L., A. Der Kiureghian and E. R. Bayo. 1981. "A Replacement for the SRSS Method in Seismic Analysis"" (not opened; paywalled journal).

**Targets**: "Table 15.1 Modal Cross-Correlation Coefficients - ζ = 0.05", with ωn = 13.87, 13.93, 43.99, 44.19, 54.42 rad/sec for modes 1-5.

| | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| 1 | 1.000 | 0.998 | 0.006 | 0.006 | 0.004 |
| 2 | 0.998 | 1.000 | 0.006 | 0.006 | 0.004 |
| 3 | 0.006 | 0.006 | 1.000 | 0.998 | 0.180 |
| 4 | 0.006 | 0.006 | 0.998 | 1.000 | 0.186 |
| 5 | 0.004 | 0.004 | 0.180 | 0.186 | 1.000 |

**Check (my calc)**: eq. 15.10 reproduces every entry to the printed 3 decimals, except ρ35, which comes out 0.179 against the printed 0.180 (rounding of the printed ω). The building's base shears (Figures 15.5-15.6) are only in figures (NOT CONFIRMED as numbers).

### 3.4 Navy shock (DDAM) on a 2-DOF foundation: Ansys VM212

**Source**: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM212.html. Reference: "O’Hara, G.J., Cunniff, P. F., “Interim Design Values for Shock Design of Shipboard Equipment”, NRL Memorandum Report 1396, 1963, p. 10". Theory: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_thry/thy_anproc7.html (section 15.7.8; equations are images).

**Definition**
- "Equipment weight, W = 20,000 lb", "Mass, M_1 (and M_2) = 10,000 lb", "Spring constant, K_1 = 1.3 x 10^6 lb/in", "Sprint constant, K_2 = 3.9 x 10^6 lb/in".
- "Acceleration spectrum computation constants (ADDAM) AF = 0.4 AA = 10.0 AB = 37.5 AC = 12.0 AD = 6.0"; "Velocity spectrum computation constants (VDDAM) VF = 0.2 VA = 30.0 VB = 12.0 VC = 6.0".
- "Shock loading is applied at the fixed base of the foundation system along the athwartship direction."
- Theory text: the shock design value is "the greater of" the minimum acceleration and "the lesser of" the acceleration and velocity-based values, "minimum acceleration (input as AMIN on the ADDAM command) defaults to 6g". The DDAM "is generally used with the NRL-SUM method of mode combination".

**Targets** (Target / MAPDL)

| Quantity | Mode 1 | Mode 2 |
|---|---|---|
| Frequency (Hz) | 46.300 / 46.333 | 114.000 / 114.036 |
| Node 20 UZ (in) | 0.1629 / 0.1629 | 0.1099 / 0.1099 |
| Node 30 UZ (in) | 0.1099 / 0.1099 | 0.1629 / 0.1629 |
| Mode coefficient | 0.1931 / 0.1931 | 0.0218 / 0.0218 |
| Participation factor | 7.0659 / 7.0659 | 1.3730 / 1.3735 |
| Shock design value (in/sec²) | 2316.000 / 2316.000 | 8133.000 / 8132.8713 |

**Check (my calc)**, using the standard NRL-1396 form, which is my reading because the Ansys equations are images:
- Modal weight Wa = Γ²g/1000 = 19.272 / 0.728 kips.
- A = AF·AA·(AB+Wa)(AC+Wa)/(AD+Wa)² gives 11.12 g (4292 in/s²) / 43.0 g.
- V = VF·VA·(VB+Wa)/(VC+Wa) gives V·ω = 2161 / 8132.8 in/s².
- D = max(6g, min(A, Vω)) = **2316** (the 6g floor = 6 x 386) and **8132.8**.
- Mode coefficient Γ·D/ω² = 0.1931 / 0.0218. All targets are reproduced.
- Combined (my calc, not published), from the tabulated modal values:
  - Node 20: 0.03146 + 0.00240 in, NRL sum 0.03385 in, SRSS 0.03155 in.
  - Node 30: 0.02122 + 0.00355 in, NRL 0.02477 in, SRSS 0.02152 in.

### 3.5 Also found
- **Abaqus 1.4.13, cantilever under the El Centro record**: https://ceae-server.colorado.edu/v2016/books/bmk/ch01s04ach49.html
  - Exact time-history peak vs. spectrum estimates: "The exact peak displacement is 59.2 mm (2.33 in), and the peak velocity is 0.508 m/sec (20 in/sec)."
  - Displacement spectrum: ABS "67.3 mm (2.65 in)", SRSS "57.1 mm (2.25 in)".
  - Velocity spectrum: ABS "70.9 mm (2.79 in)", SRSS "61.0 mm (2.40 in)".
  - "The comparison is based on the response spectrum values obtained with the assumption of no damping".
  - Exact frequencies: .729, 4.567, 12.787, 25.058, 41.423, 61.878 Hz.
  - The column dimensions are only in a figure (NOT CONFIRMED). The record is in the public deck cantilever_quakedata.inp. The spectra must be generated (Fortran program cantilever_spectradata.f), so this is a weaker test than 3.1.
- **Ansys VM284**, tank on legs, SRSS of four modes plus missing mass (Biswas & Duff 1978): https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM284.html
  - Target absolute accelerations run from 0.500 g (elevation 0) to 3.006 g (200 in). Ansys's ratios are 0.95-1.05.
  - The spectrum is in a figure and the listing (listing not opened).
- **Abaqus Example Problems 2.2.3**, 4-storey frame, ABS/SRSS/TENP/NRL/CQC vs time history: https://ceae-server.colorado.edu/v2016/books/exa/ch02s02aex82.html
  - Base shears (kip): time history –25.5 / 14.0 / –37.0 / –22.8, CQC/ALG 23.3 / 13.0 / 29.0 / 20.7.
  - These are code results on an El Centro spectrum, not an exact target.

---

## 4. Rotor dynamics with bearings

How this section was checked:
- The rotor pages were downloaded with curl and their text extracted. I re-opened VM247, VM254, the ROSS validation page and NASA CR-2083 myself to confirm the key numbers quoted below.
- The (my calc) rotor values come from an own beam FE model: Timoshenko / Euler-Bernoulli, 4 DOF per node, consistent and rotary mass, gyroscopic matrix. It was written for this research (scratch script, not part of SolverStudio).

### 4.1 RECOMMENDED: Nelson-McVaugh rotor, isotropic undamped bearings (Ansys VM247, Altair OS-V 1000)

**Sources**
- Ansys VM247 "Campbell Diagrams and Critical Speeds Using Symmetric Bearings": https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM247.html
- Input listing: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM247TXT.html
- Altair OS-V 1000: https://help.altair.com/hwsolvers/os/topics/solvers/os/complex_eigenvalue_analysis_rotor_bearing_verification_r.htm
- Both cite Nelson & McVaugh, "The Dynamics of Rotor-Bearing Systems Using Finite Elements", ASME J. Eng. Industry 98, 593-600, 1976 (paywalled, not opened).

**Inputs** (Ansys quotes)
- Material: "E_11 = 2.078E11 Pa", "G_12 = 1.0E12 Pa", "DENS = 7806 kg/m^3".
- Disk: "Mass = 1.401 kg", "Polar inertia = .002 kg m^2", "Diametral inertia =.00136 kg m^2".
- Bearings: "Spring constant = 4.378E7 N/m". "Two undamped linear bearings were located at positions four and six."
- Physics: "No shear effect is included". "The CORIOLIS command is activated in a stationary reference frame to apply gyroscopic effect".
- Spin: "Spin (1) = 0 rpm" … "Spin (4) = 105,000 rpm".
- Listing: "ET,1,BEAM188,,,2" (quadratic beam). The disk is a MASS21 at node 5 ("R,20,1.401,1.401,1.401,0.002,0.00136,0.00136"). The bearings are COMBIN14 springs in Y and Z at nodes 11 and 15.
- Altair: "207.8 GN/m^2", "7806 kg/m^3", "k22 = k33 = 4.378 x e7 N/m".

**Shaft geometry** (from the input listing; cm; D = outer diameter, d = bore). The disk is at z = 8.89 cm and the bearings at z = 16.51 and 28.70 cm.

| El. | z from-to | D | d |
|---|---|---|---|
| 1 | 0-1.27 | 1.02 | - |
| 2 | 1.27-5.08 | 2.04 | - |
| 3 | 5.08-7.62 | 1.52 | - |
| 4 | 7.62-8.89 | 4.06 | - |
| 5 | 8.89-10.16 | 4.06 | - |
| 6 | 10.16-10.67 | 6.60 | - |
| 7 | 10.67-11.43 | 6.60 | 3.04 |
| 8 | 11.43-12.70 | 5.08 | 3.56 |
| 9 | 12.70-13.46 | 5.08 | - |
| 10 | 13.46-16.51 | 2.54 | - |
| 11 | 16.51-19.05 | 2.54 | - |
| 12 | 19.05-22.86 | 3.04 | - |
| 13 | 22.86-26.67 | 3.04 | - |
| 14 | 26.67-28.70 | 2.54 | - |
| 15 | 28.70-30.48 | 2.54 | - |
| 16 | 30.48-31.50 | 7.62 | - |
| 17 | 31.50-34.54 | 4.06 | - |
| 18 | 34.54-35.50 | 4.06 | 3.04 |

Listing quotes: "SECDATA,DIAM(I)/2", "DIAM(1) = 1.02E-2", "SECDATA,(DIAM(7)/2 - (DIAM(7) - 3.04E-2)/2),DIAM(7)/2", "N,19,35.5E-2".

**Trap**
- The VM247 page table is headed "Inner/Outer Diameter (cm)" but lists radii (0.51, 1.02, 0.76, …), and has "203" for 2.03.
- VM254's table lists outer diameters but inner radii.
- The input listing is authoritative. The (my calc) model built from it reproduces the published results.

**Published whirl speeds (rpm)**
- VM247 note: "the values listed from the reference article are the whirl speeds (frequencies) and not the critical speeds. Also, the definition of the ratio differs between the reference article and this application. In the article, the whirl ratio equals the rotational velocity divided by the frequency. In this application, the ratio is the slope, which is equal to the frequency divided by the rotational velocity."
- For slope 4 the article values "are divided by 4 so that they can be compared to the critical" speeds.

| Mode | Slope 1, Nelson-McVaugh | Ansys (ratio) | Altair (ratio) | Slope 4: NM/4 | Ansys (ratio) | Altair |
|---|---|---|---|---|---|---|
| 1 BW1 | **15470** | 15478.5247 (1.001) | 15433.38 (0.998) | **4015** | 4013.3857 (1.000) | 4002.56 |
| 2 FW1 | **17159** | 17128.0842 (0.998) | 17069.22 (0.995) | **4120.25** | 4116.1717 (0.999) | 4102.75 |
| 3 BW2 | **46612** | 46711.5585 (1.002) | 46975.50 (1.008) | **11989.25** | 12015.4449 (1.002) | 12063.20 |
| 4 FW2 | **49983** | 50093.9640 (1.002) | 50221.98 (1.005) | **12200** | 12227.0010 (1.002) | 12267.90 |
| 5 BW3 | **64752** | 64875.3791 (1.002) | 65122.80 (1.006) | **18184.25** | 18205.2845 (1.001) | 18353.40 |
| 6 FW3 | **96547** | 95636.2738 (0.991) | 92419.20 (0.957) | **20162.25** | 20127.0570 (0.998) | 20116.80 |

The BW/FW labels are my calc. Altair also lists two more whirl ratios; in Nelson-McVaugh's definition (spin/whirl) these are whirl frequencies in cpm (my calc):
- Whirl ratio 0.5 ("Engine Order-2X"): 15858, 16700, 47520, 49204, 69640, 85552.
- Whirl ratio 2 (0.5X): 14758, 18148, 44695, 51430, 58424, 111455.

Listing typo: "*VFILL,VALUE(6,1),DATA,96457", while the page and Altair print 96547. Use 96547.

**Check (my calc)**: 18 Euler-Bernoulli elements with rotary inertia and gyroscopics; critical speeds from K q = w²(M − iG/s) q.

| Case | Mode 1 | Mode 2 | Mode 3 | Mode 4 | Mode 5 | Mode 6 |
|---|---|---|---|---|---|---|
| Slope 1 (rpm) | 15486 | 17148 | 46749 | 50127 | 64857 | 95871 |
| Slope 4 (rpm) | 4017 | 4121 | 12025 | 12236 | 18188 | 20129 |
| 2X (cpm) | 15868 | 16698 | 47660 | 49349 | 69698 | 85301 |
| 0.5X (cpm) | 14783 | 18119 | 44823 | 51573 | 58562 | 110475 |

- Modes 1-5 are within 0.3 % of Nelson-McVaugh; mode 6 is 0.2-0.9 % low.
- The zero-speed natural frequencies are 16272 / 48527 / 76338 cpm (my calc only, not published).

### 4.2 Same rotor with cross-coupled bearings (Ansys VM254, Altair OS-V 1010)

**Sources**
- https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM254.html (listing Hlp_V_VM254TXT.html)
- https://help.altair.com/hwsolvers/os/topics/solvers/os/complex_eigenvalue_analysis_rotor_bearing2_verification_r.htm

**Inputs**: as 4.1, except
- Bearings: "K11 = K22 = 3.503E7 N/m K12 = K21 = -8.756E6 N/m" (undamped). Altair prints "k23 = k32 = -8.756 N/m", missing the e6.
- "G_12 = 1.0E14 Pa".
- PIPE16 / PIPE288 shaft, COMBI214 bearings.

**Targets**: page heading "Backward and forward whirl speeds for slope = 1 @ 100,000 rpm". The listing reads the frequencies at the 100,000 rpm load step ("*GET,F1,CAMP,1,FREQ,6", then "F1*60"), so these are whirl frequencies in cpm at 100,000 rpm.

| Mode | Nelson-McVaugh | Ansys PIPE16 | Ansys PIPE288 | Altair | My calc |
|---|---|---|---|---|---|
| 1 BW | **10747** | 10808.6349 (1.006) | 10815.9699 (1.006) | 10764 | 10808.7 |
| 2 FW | **19665** | 19610.7142 (0.997) | 19622.0733 (0.998) | 19518 | 19610.9 |
| 3 BW | **39077** | 39186.3163 (1.003) | 39222.3302 (1.004) | 39300 | 39186.4 |
| 4 FW | **47549** | 47690.8995 (1.003) | 47772.2853 (1.005) | 47964 | 47691.0 |
| 5 BW | 55079 (Altair only) | - | - | 55338 | 55238 |
| 6 FW | 94510 (Altair only) | - | - | 91680 | 94045 |

Note (my calc): the bearing matrix has principal stiffnesses 3.503e7 ± 8.756e6 = 4.3786e7 and 2.6274e7 N/m at 45°. A diagonal bearing kyy = 4.3786e7, kzz = 2.6274e7 gives identical frequencies, so this case is also an orthotropic-bearing test.

### 4.3 Friswell et al. (2010) Examples 5.9.x, as quoted by ROSS

**Sources**
- https://ross.readthedocs.io/en/latest/validation.html ; statements in https://ross.readthedocs.io/en/latest/user_guide/example_17.html (5.9.1) and https://ross.readthedocs.io/en/latest/user_guide/example_31.html (5.9.5)
- Test values: https://raw.githubusercontent.com/petrobras/ross/main/ross/tests/test_examples.py
- Disk formulas: https://raw.githubusercontent.com/petrobras/ross/main/ross/disk_element.py
- The book itself (Friswell, Penny, Garvey, Lees, *Dynamics of Rotating Machines*, CUP 2010) is not public and was not opened. Its numbers come through ROSS, a secondary source.

**Inputs** (ROSS quoting the book, Example 17)
- "A 1.5-m-long shaft ... has a diameter of 0.05 m. The disks are keyed to the shaft at 0.5 and 1 m from one end. The left disk is 0.07 m thick with a diameter of 0.28 m; the right disk is 0.07 m thick with a diameter of 0.35 m."
- "For the shaft, E = 211 GN/m2 and G = 81.2 GN/m2. There is no internal shaft damping. For both the shaft and the disks, p = 7,810 kg/m3."
- "These bearings are isotropic and have a stiffness of 1 MN/m in both the x and y directions. The bearings contribute no additional stiffness to the rotational degrees of freedom and there is no damping or cross-coupling in the bearings."
- "Create an FE model of the shaft using six Timoshenko beam elements and investigate the dynamics of the machine at 0 and 4,000 rev/min."

**How ROSS models it**
- Disks are annuli (bore 0.05 m) "as per [Friswell 2010] appendix 1": m = ρπw(do² − di²)/4, Ip = m(do² + di²)/8, Id = Ip/2 + m·w²/12.
- Disk properties (my calc): 32.590 kg, Id 0.17809, Ip 0.32956 kg·m²; and 51.525 kg, Id 0.42358, Ip 0.80508 kg·m².
- Shear coefficient: Cowper κ = 6(1+ν)/(7+6ν), with ν = E/2G − 1 = 0.29926, giving κ = 0.8863.

**Variants** (test file)
- 5.9.2: kyy = 0.8 MN/m.
- 5.9.3: kyy = 0.2 MN/m.
- 5.9.5: "a damping of 3 kNs/m in each direction".
- 5.9.9 (overhung): bearings at 0 and 1.0 m, 10 MN/m each; the 0.35 m disk at 1.5 m.

**Published values**
- ROSS: "The book reports the natural frequencies at 0 rpm and at 4000 rpm"
- "book_0rpm = np.array([86.66, 86.66, 274.31, 274.31, 650.41, 716.78])"
- "book_4000rpm = np.array([85.39, 87.80, 251.78, 294.71, 600.18, 650.41])"

| Case | 0 rpm | 4000 rpm | My calc (6 elements) |
|---|---|---|---|
| 5.9.1 (rad/s) | 86.66, 86.66, 274.31, 274.31, 650.41\*, 716.78 | 85.39, 87.80, 251.78, 294.71, 600.18, 650.41\* | all lateral values within 0.005 % |
| 5.9.2 (rad/s) | 82.65, 86.66, 254.52, 274.31, 650.41\*, 679.49 | 82.33, 86.86, 239.64, 287.25, 583.49, 650.41\* | exact |
| 5.9.3 (Hz, 4000 rpm only) | - | 8.545, 13.77, 22.35, 44.06, 78.76, 120.4 | 8.545 … 120.38 |
| 5.9.5 wn (Hz) | 13.91, 13.91, 48.18, 48.18, 137.06, 137.06 | 13.70, 14.09, 43.61, 52.18, 103.52\*, 122.37 | exact |
| 5.9.5 wd (Hz) | 13.89, 13.89, 46.54, 46.54, 103.22, 103.22 | 13.68, 14.07, 41.98, 50.65, 103.52\*, 104.25 | exact |
| 5.9.9 (rad/s) | 90.14, 90.14, 630.73, 630.73, 830.43, 830.43 | 76.19, 103.91, 565.99, 634.23, 647.75, 1174.2 | exact |

- \* 650.41 rad/s (103.52 Hz) does not change with speed and is undamped. A torsional model gives exactly 650.41 rad/s (my calc), so it is the first torsional mode in ROSS's 6-DOF-per-node model. A lateral-only code must skip it. Whether the book itself lists it is NOT CONFIRMED.
- The test file divides the 5.9.3 values by 2π, but the numbers are Hz; that test's tolerance is 1 (100 %).
- 5.9.4 (cross-coupled) could not be reproduced with kxy = 0.5 MN/m: NOT CONFIRMED, do not use.
- Synchronous critical speeds of 5.9.1 (my calc only, not published): 825.1 / 829.9 / 2487.8 / 2756.1 / 5379.5 / 8840.6 rpm.

### 4.4 Jeffcott rotor closed forms with flexible, damped bearings

**(a) NASA CR-2083** (R. G. Kirk and E. J. Gunter, 1972; public NASA report): https://ntrs.nasa.gov/api/citations/19720020849/downloads/19720020849.pdf, report pp. 4-6.

Formulas (the OCR text layer is garbled; read from rendered pages):
- Eq. 9, effective stiffness and damping at the disk:
  - K2 = [KbKs(Ks+Kb) + Ks(ωCb)²] / [(Ks+Kb)² + (ωCb)²]
  - C2 = Ks²Cb / [(Kb+Ks)² + (ωCb)²] + Cs
- Unbalance response: R2 = M2·eu·ω² / sqrt((K2 − M2ω²)² + (ωC2)²).
- Eq. 11: "The rotor undamped, or natural critical speed is given by ωc = sqrt(K2/M2) = sqrt(KbKs/((Kb + Ks)M2))".
- Eq. 12, amplification factor: A = K2/(ωc·C2).

Example I:
- "Consider a 97 lb. disc centered on a uniform massless elastic shaft". "the bearing stiffness Kb/2 is 500,000 lb/in and that the effective shaft stiffness Ks at the disc station is 333,000 lb/in".
- "K2 = KsKb/(Ks + Kb) = 1 x 0.333 x 10^12/(1 + 0.333)10^6 = 250,000 lb/in"; "ωc = sqrt(250,000/0.25) = 1,000 rad/sec or Nc = 9,550 RPM".
- With Cs = 15 and "Cb/2 is 80 lb - sec/in": "C2 ... = 25 lb - sec/in"; "ACR = A = 250,000/(1,000 x 25) = 10.0". The C2 line prints "1.5 +" for Cs = 15 (typo).
- (my calc) With unrounded inputs (Kb = 1e6 lb/in total, M2 = 97/386.09): K2 = 249,812 lb/in, ωc = 997.2 rad/s (9522 rpm), C2 = 24.985 lb·s/in, A = 10.03.

**(b) Ansys VM-WB-MECH-091** (Workbench VM; reference "Any basic vibration analysis book"): https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/wb_vm/wbvt_VM-WB-MECH-091.html
- "A disc with mass of 5 kg is mounted midway on a simply supported shaft of diameter 0.01 m and length 0.5 m ... The center of gravity of the disc is 5 x 10^-3 m away from the geometric center. The equivalent viscous damping at the center of the disc is 40 N⋅sec/m. The shaft rotates axially at 740 RPM."
- Material: "E = 2 x 10^11 Pa", "ρ = 1 x 10^-14 kg/m^3" (massless shaft).
- Formulas (equation images): K = 48EI/L³, ωn = sqrt(K/m), ξ = C/(2mωn), Y = e·r²/sqrt((1−r²)² + (2ξr)²).
- Published: "@ 740 RPM (12.333 Hz) (m) | 0.018024 | 0.018039 | 0.083" (target | Mechanical | error %).
- (my calc): K = 37,699 N/m, ωn = 86.832 rad/s (829.19 rpm), ξ = 0.046066, r = 0.89244, Y = 0.018140 m. That is 0.64 % above the printed target; the target follows only if ωn = 86.898 rad/s. For a tight test use the formula, not 0.018024.

### 4.5 Also found
- **COMSOL "dual rotors"** (J. S. Rao, *Rotor Dynamics*, example 8.11; data and critical speeds on the page): https://doc.comsol.com/6.4/doc/com.comsol.help.models.rotor.dual_rotors/dual_rotors.html
  - Material: "8304 kg/m3", "206.9 GPa", ν 0.3.
  - Disks (m, Ip, Id): station 2 4.904 kg, 0.02712, 0.01356; station 5 4.203, 0.02034, 0.01017; station 8 3.327, 0.01469, 0.007345; station 9 2.227, 0.00972, 0.00486.
  - Bearings: 27.95 MN/m at station 1; intershaft 8.7598 MN/m; 17.519 MN/m at stations 6 and 7.
  - Speeds: outer rotor "fr2 | 1.5*fr".
  - Inner-rotor critical speeds, Rao (COMSOL), rad/s: 660 (658), 863 (866), 1423 (1430), 1606 (1612), 2125 (2118), 2283 (2270).
  - Outer-rotor critical speeds, Rao (COMSOL), rad/s: 687 (685), 822 (823), 1462 (1467), 1584 (1589), 2175 (2171), 2274 (2278).
  - (my calc) Timoshenko model: within 0.3 % of COMSOL.
- **Altair OS-V 1030, rigid Jeffcott with gyroscopics** (Genta 2005): https://help.altair.com/hwsolvers/os/topics/solvers/os/rigid_jeffcott_model_verification_r.htm
  - Formula: ω = [Jp·Ω ± sqrt(Jp²Ω² + 4·Jt·K22)]/(2·Jt).
  - Table (Hz, forward / backward): 245.7213 / 245.7213 at 0 Hz spin; 255.254 / 236.5446 at 10; 296.9069 / 203.3599 at 50; 356.4728 / 169.3789 at 100.
  - Jp, Jt and K22 are only in the model file. Implied (my calc): Jp/Jt = 1.8709 and sqrt(K22/Jt) = 245.72 Hz.
- **Ansys VM261** (rotating beam with internal viscous damping; Zorzi & Nelson): https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM261.html
  - Targets: forward critical speeds "4950" and "10500" rpm. The log decrements are "obtained from Figure 3".
  - Ansys gets 5107 (1.032) and 10694 (1.018). My model gives 5000 and 10523 rpm. Weak benchmark.
- **Lalanne & Ferraris**: no public page printing one of their examples with numbers was found (NOT CONFIRMED).

---

## 5. Thermal contact (gap) conductance

I re-opened the Lienhard PDF, Ansys VM23 and the CalculiX 2.24 manual myself to confirm the quotes below.

### 5.1 1-D series resistance with an interfacial conductance (formula source and worked example)

**Source**: J. H. Lienhard IV and V, *A Heat Transfer Textbook*, 6th ed., "Version 6.00 dated 19 April 2024". Free PDF; the front matter says "authors grant you the right to download and print it for your personal use or for non-profit instructional use".
- URL: https://ahtt.mit.edu/wp-content/uploads/2024/04/AHTTv600.pdf (redirects to an MIT-hosted copy).
- Locations: §2.3 pp. 76-77, Problem 2.30 p. 92, Table A.1 p. 739.

**Definition (p. 76)**: "We model the temperature change using an interfacial conductance, hc, in series with the solid materials on either side. The coefficient hc is similar to a heat transfer coefficient and has the same units, W/m2K. If ∆T is the additional temperature difference across an interface of area A, then Q = Ahc∆T. It follows that Q = ∆T/Rt for a contact resistance Rt ≡ 1/(hcA) in K/W."

**Example 2.9 (p. 77)**
- "Heat flows through two stainless steel slabs (k = 18 W/m·K) that are pressed together. The slab area is A = 1 m2. How thick must the slabs be for contact resistance to be negligible?"
- "Rtequiv = L/kA + 1/hcA + L/kA = 1/A (L/18 + 1/hc + L/18)". "Since hc is about 3,000 W/m2K, ..." "If L = 3 cm, the error is about 10%."
- (my calc) Contact share = (1/3000)/(2·0.03/18 + 1/3000) = 0.0909.

**Formula to implement** (restating the quoted relations), per unit area:
- q'' = (T1 − T2)/(L1/k1 + 1/h_c + L2/k2)
- Temperature jump at the interface: ΔT_c = q''/h_c
- Secondary: Wikipedia "Thermal contact conductance", Eq. (2), "q = (T1 − T3)/(X_A/(k_A A) + 1/(h_c A) + X_B/(k_B A))": https://en.wikipedia.org/wiki/Thermal_contact_conductance

**Typical h_c values**, Table 2.1 (p. 76): "normal surface finishes and moderate contact pressures (about 1 to 10 atm). Air gaps not evacuated unless so indicated."

| Pair | h_c (W/m²K) |
|---|---|
| Stainless steel / stainless steel | 2,000-3,700 |
| Aluminum / aluminum | 2,200-12,000 |
| Copper / copper | 10,000-25,000 |
| Iron / aluminum (70 atm pressure) | 45,000 |

**Worked case with a printed answer, Problem 2.30 (p. 92)**
- "calculate hc if the slabs are 2 cm thick copper and 1.5 cm thick aluminum, if q is 30,000 W/m2, and if the two temperatures are 15◦C and 22.1◦C. [hc = 8, 122 W/m2K]".
- k is taken from Table A.1 (20 °C): Al "237", Cu "398" W/m·K.
- (my calc) Drops: Cu 1.5075 K, Al 1.8987 K, contact 7.1 − 3.4062 = 3.6937 K, so h_c = **8121.9 W/m²K**.
- (my calc) FE form: Cu outer face 22.1 °C, Al outer face 15.0 °C, h_c = 8122. Gives q'' = 30,000 W/m², Cu interface 20.5925 °C, Al interface 16.8987 °C.

### 5.2 RECOMMENDED FE case: Ansys VM23 "Thermal-structural Contact of Two Bodies" (gap closes; exact series answer)

**Sources**: https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/ans_vm/Hlp_V_VM23.html ; listing Hlp_V_VM23TXT.html ("Reference: Any Basic Mechanics Text")

**Problem statement**: "Two bodies, A and B, are initially at a temperature of 100°C. A temperature of 500°C is then imposed at the left edge, E A1, of A. Further, the right edge, E B2, of B is heated to attain a temperature of 850°C and is subsequently cooled back to 100°C. Compute the interface temperature (right edge) of A, E A2, and the amount of heat flow through the interface when the right edge of E B2 is at 600°C and 850°C, respectively. Also, compute the heat flow through the interface when B is subsequently cooled to 100°C."

**Data**
- "E = 10 x 10^6 N/m^2", "K = 250 W/m°C", "α = 12 x 10^-6 m/m°C", "Contact Conductance = 100 W/°C (per contact element)".
- "h = 0.1 m", ℓ1 = 0.4 m, ℓ2 = 0.5 m, "δ = 0.0035 m", "T ref = 100°C".
- Listing:
  - Nodes "N,2,0.4", "N,3,(0.4+0.0035)", "N,4,(0.9+0.0035)" (A: x = 0-0.4, B: 0.4035-0.9035 m, both 0.1 m high).
  - Two CONTA175 elements with "RMORE,,100".
  - Both outer ends fixed in x ("D,1,UX,,,5,4", "D,4,UX,,,8,4"), so thermal expansion closes the gap.
  - "NSUBST,3".

**Targets** (Target / MAPDL)

| Element | T at E_B2 | T at E_A2 (°C) | Q (W) |
|---|---|---|---|
| PLANE13 | 600 °C | **539.0** / 539.0 | **2439.0** / 2439.0 |
| PLANE13 | 850 °C | **636.6** / 636.6 | **8536.6** / 8536.6 |
| PLANE13 | 100 °C | - | **0.0** / 0.0 |
| PLANE223 | 600 °C | 539.0 / 539.0 | 2450.6 / 2450.6 |
| PLANE223 | 850 °C | 636.6 / 636.6 | 8588.7 / 8588.7 |
| PLANE223 | 100 °C | - | 0.0 |

The listing carries the targets to more digits: "539.02,2439.02" and "636.59,8536.59" (PLANE13); "539.01,2450.64" and "636.65,8588.71" (PLANE223).

**Check (my calc)**
- Unit thickness, so the cross-section is 0.1 m².
- R_A = 0.4/(250·0.1) = 0.016, R_c = 1/(2·100) = 0.005, R_B = 0.020 °C/W.
- At 600 °C: Q = 100/0.041 = **2439.02 W**, T_A2 = 500 + 0.016Q = **539.02 °C**. At 850 °C: **8536.59 W**, **636.59 °C**. So the PLANE13 targets are exactly the series solution with the gap closed.
- Free thermal growth at 600 °C is 4.87 mm, more than the 3.5 mm gap.
- Why the PLANE223 targets are about 0.5 % higher is NOT CONFIRMED (probably updated geometry under large deflection).
- Per-area conductance for a code like CalculiX: h_c = 200 W/°C / 0.1 m² = **2000 W/m²°C**, which is 2.0 N/(mm·s·K) in {mm, N, s, K}.

**Ansys definition** (Contact Technology Guide §7.1.4.1): https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/ans_ctec/Hlp_ctec_thercon.html
- TCC is the "thermal contact conductance coefficient, having units of heat/(time * temperature) for force-based node-to-surface contact, or units of heat/(time * temperature * area) for the traction-based model".
- "When not in contact, however, it is assumed that no heat is transferred across the interface."

### 5.3 CalculiX CCX manual: syntax and units of thermal contact

**Source**: "CalculiX CrunchiX USER'S MANUAL version 2.24", Guido Dhondt (the title page is dated "November 10, 2026"): http://www.dhondt.de/ccx_2.24.pdf. Version 2.23 is on the same site. Printed page numbers are given below.

**§7.66 \*GAP CONDUCTANCE (pp. 523-524)**
- "Keyword type: model definition, surface interaction".
- "This option allows for the definition of the conductance across a contact pair. The conductance is the ratio of the heat flow across the contact location and the temperature difference between the corresponding slave and master surface (unit: [energy]/([time]*[area]*[temperature])). The gap conductance is a property of the nonlinear contact spring elements generated during contact. This means that heat flow will only take place at those slave nodes, at which a contact spring element was generated. Whether or not a contact spring element is generated depends on the pressure-overclosure relationship on the *SURFACE BEHAVIOR card."
- Node-to-face: "if the pressure-overclosure relationship is linear or tabular a contact spring element is generated if the gap clearance does not exceed c0 √A, where A is the representative area at the slave node, or 10−10 if this area is zero (can happen for 2-dimensional elements). Default for c0 is 10−3, its value can be changed for a linear pressure-overclosure relationship." And: "if the pressure-overclosure relationship is exponential a contact spring area is generated if the gap clearance does not exceed c0 (cf. *SURFACE BEHAVIOR)."
- Face-to-face: "if the pressure-overclosure relationship is tied a contact spring element is generated no matter the size of the clearance"; "else a contact spring element is generated if the clearance is non-positive."
- Dependencies: "The conductance coefficient can be defined as a function of the contact pressure and the mean temperature of slave and master surface. Alternatively, the conductance can be coded by the user in the user subroutine gapcon.f, cf Section 8.4.11. In the latter case the option USER must be used on the *GAP CONDUCTANCE card."
- Syntax: "First line: *GAP CONDUCTANCE; Enter the parameter USER if appropriate". "Following sets of lines define the conductance coefficients in the absence of the USER parameter: First line in the first set: Conductance. Contact pressure. Temperature. Use as many lines in the first set as needed to define the conductance versus pressure curve for this temperature. Use as many sets as needed to define complete temperature dependence."
- Example: "*GAP CONDUCTANCE" / "100.,,273." "defines a conductance coefficient with value 100. for all contact pressures and all temperatures." The manual lists no example file ("Example files: .").

**Related sections**
- §8.4.11 gapcon.f (pp. 650-651):
  - Scope: "This subroutine is used to define the gap conductance across a contact pair (penalty contact only)."
  - Inputs: "d(1) separation between the surfaces", "d(2) pressure transmitted across the surfaces", "temp(1) temperature at the slave node", "temp(2) temperature at the corresponding master position".
  - Output: "ak(1) gap conductance".
- §7.130 \*SURFACE INTERACTION (p. 618):
  - "There is one required parameter, NAME".
  - "If used for penalty contact the surface interaction definition must contain a *SURFACE BEHAVIOR card."
  - "Surface interaction data requests outside the defined ranges are extrapolated in a constant way."
- §7.22 \*CONTACT PAIR (pp. 439-441):
  - "There are two required parameters: INTERACTION and TYPE".
  - "The TYPE parameter can take the value NODE TO SURFACE, SURFACE TO SURFACE, MORTAR or MASSLESS."
  - Data line: slave surface "(can be nodal or element face based)", master "(must be based on element faces)".
- §7.129 \*SURFACE BEHAVIOR (p. 617): "Due to programming restraints the use of a tabular pressure-overclosure relationship in a thermomechanical calculation implies the use of a *GAP CONDUCTANCE card defining the thermal conductance across the contact elements."
- §6.7.8 (p. 248): "The mortar method is only available for the *STATIC procedure. Consequently, it can not be used for dynamic calculations, heat transfer calculations or (un)coupled temperature-displacement calculations". So thermal contact in CalculiX means penalty contact.
- §7.67 \*GAP HEAT GENERATION (pp. 524-525), frictional heating:
  - "It can only be used for face-to-face penalty contact and is only activated in the presence of slip."
  - Data line: "heat conversion factor η (0 < η ≤1)", "surface weighting factor f (0 ≤f ≤1)", "differential tangential velocity".
  - Placement: "must be placed underneath the *SURFACE INTERACTION card to which it belongs".
- Units: the manual's Table 1 (p. 16) gives the film coefficient, which has the same unit, as 1 W/m²K = 10⁻³ N/(mm·s·K) in {mm, N, s, K}.
- Older wording (v2.7 HTML manual, 2014): "Right now, gap conductance is only taken into account for penalty contact." https://web.mit.edu/calculix_v2.7/CalculiX/ccx_2.7/doc/ccx/node209.html
- What happens with no \*GAP CONDUCTANCE card is not stated in the manual (NOT CONFIRMED; presumably no conduction across the pair).

### 5.4 CalculiX's own regression deck for gap conductance (contact7)

**Source**: http://www.dhondt.de/ccx_2.24.test.tar.bz2, files `contact7.inp` and `contact7.dat.ref`. `contact8.inp` and `contact9.inp` are the coupled temperature-displacement variants.

**Deck**
- "**   Structure: two cubes on top of each other." / "**   Test objective: gap conductance; heat transfer".
- Lower block 1x1x1 (C3D8I). Upper block 0.2x0.2 in section, turned 45° about z (corner nodes "9, 5.00000e-01, 6.41421e-01, 1.00000e+00" etc.) and 0.2 high (z = 1.0-1.2). Initial temperature 0. Re-opened and confirmed.
- Cards: "*CONDUCTIVITY 1.E-2", "*CONTACT PAIR,INTERACTION=SI1,TYPE=NODE TO SURFACE", "*SURFACE,NAME=Sslav,TYPE=NODE", "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR 1.E7,3.", "*GAP CONDUCTANCE 1.", "*HEAT TRANSFER .0001,.006", "Nfix1,11,11,0." and "Nfix2,11,11,1000.".

**Reference output at t = 0.006**: lower-block top nodes "1.643808E+02", slave nodes "1.780795E+02".

**Check (my calc), steady 1-D series**
- R_up = 0.2/(0.01·0.04) = 500 and R_low = 1/(0.01·1) = 100.
- With the true contact area 0.04, the series model gives 160.000 / 200.000. This does not match.
- With an effective conductance area of 0.12, it gives 164.384 / 178.082, which matches the reference to 0.002 %.
- Inference (NOT CONFIRMED in the manual): with a node-based slave surface, each slave node gets 1/4 of the three 0.04 m² faces of the upper hex at that corner.
- So for a clean benchmark use an element-face slave surface.

---

## 6. Membrane stresses in pressure-vessel heads

I re-opened the Jawad excerpt, the Scapin paper and the Abaqus LE7 page myself to confirm the quotes below.

### 6.1 Ellipsoidal head (a = equatorial semi-axis, b = polar semi-axis)

**Source**: M. H. Jawad, *Stress in ASME Pressure Vessels, Boilers, and Nuclear Components* (Wiley/ASME, 2018), Chapter 1 "Membrane Theory of Shells of Revolution". Wiley's free publisher excerpt: https://catalogimages.wiley.com/images/db/pdf/9781119259282.excerpt.pdf. No licensee mark. The equations were read from the rendered p. 17, because the text layer drops brackets and √.

**Geometry**: "r = r2 sinϕ, ds = r1 dϕ, and dr = ds cosϕ (1.1)". ϕ is the angle of the shell normal from the axis (0 at the apex, 90° at the equator); r1 is the meridional radius, r2 the normal distance to the axis.

**Equations** (stress = N/t)
- (1.16) Nϕ = p r2/2
- (1.17) Nθ = p r2 (1 − r2/(2r1))
- Principal radii: r1 = a²b²/(a² sin²ϕ + b² cos²ϕ)^{3/2}, r2 = a²/(a² sin²ϕ + b² cos²ϕ)^{1/2}
- (1.18) Nϕ = (pa²/2)·1/(a² sin²ϕ + b² cos²ϕ)^{1/2}
- (1.19) Nθ = (pa²/2b²)·[b² − (a² − b²) sin²ϕ]/(a² sin²ϕ + b² cos²ϕ)^{1/2}
- (1.20) apex: "Nϕ = Nθ = Pa²/2b"
- (1.21) "For a 2 : 1 head with a/b = 2 and a = D/2 … Nϕ = Nθ = 0.5PD"
- (1.22) F&D head "a/b = 2.96 … Nϕ = Nθ = 0.74PD"
- Sphere (1.13): "Nϕ = Nθ = PR/2 = PD/4"

**Sign statement**: "Equation (1.18) for the longitudinal force, Nϕ, is always in tension regardless of the a/b ratio. Equation (1.19) for Nθ on the other hand gives compressive circumferential forces near the equator when the value a/b ≥ √2."

**Equator (my calc** from (1.18)-(1.19) at ϕ = 90°): σϕ = pa/(2t), σθ = (pa/t)(1 − a²/(2b²)). Compressive if a/b > √2.

**Published worked example, Example 1.4**
- "Determine the required thickness of a 2 : 1 ellipsoidal head with a = 30 inches, b = 15 inches, and P = 500 psi, and allowable stress in tension is S = 20,000 psi."
- Solution: "At the apex, ϕ = 0, and from Eqs. (1.18) and (1.19), Nϕ = Pa and Nθ = Pa". "At the equator, ϕ = 90, ... Nϕ = Pa/2 and Nθ = −Pa". "Thus, the required thickness is t = Pa/S = 500(30)/20,000 = 0.75 inch."
- (my calc) With t = 0.75 in:

| Location | σϕ (psi) | σθ (psi) |
|---|---|---|
| Apex | **20,000** | **20,000** |
| Equator | **10,000** | **−20,000** |

- (my calc) The hoop stress is zero at sin²ϕ = b²/(a² − b²), i.e. ϕ = 35.264° (r = 0.8165a) for a 2:1 head.

**SI test set (my calc)**: a = 500, b = 250, t = 10 mm, p = 1 MPa.

| Location | σϕ (MPa) | σθ (MPa) |
|---|---|---|
| Apex | 50.000 | 50.000 |
| ϕ = 35.264° | 35.355 | 0.000 |
| Equator | 25.000 | −50.000 |

**Secondary, x-y form**: Wang et al., Sci. Rep. 11:22900 (2021), CC BY 4.0, https://pmc.ncbi.nlm.nih.gov/articles/PMC8617241/.
- Eq. (8): "R 1 = ( a 4 y 2 + b 4 x 2 ) 1.5 / ( a 4 b 4 ) , R 2 = ( a 4 y 2 + b 4 x 2 ) 0.5 / b 2".
- Membrane terms: PR2/(2t) (meridional) and PR2/(2t)·(2 − R2/R1) (hoop).
- Do not use its FE/experiment comparison: errors are "up to even 600%" and the data are in figures only.

### 6.2 Torispherical head (crown radius R_s, knuckle radius R_t, cylinder radius R_c)

**Sources**
- M. Scapin, "Introduction to Mechanics and Structures", CERN Accelerator School proceedings (Sint-Michielsgestel 2024), arXiv:2604.05810: https://arxiv.org/pdf/2604.05810 (pp. 12 and 14, read from rendered pages)
- The Jawad excerpt (6.1) for head proportions

**Quoted from Scapin**
- Eq. (9): Nφ = pr/(2 sin φ), where r is the parallel-circle radius. Eq. (10): Nφ/rφ + Nϑ/rϑ = p.
- "A common design choice (Fig. 15) is therefore to construct the head using a spherical crown of radius Rs equal to twice the cylinder radius Rc, which allows the maximum membrane forces to be equalised, connecting it to the cylindrical shell through a toroidal knuckle of small radius Rt. A common design choice is to assume Rt = Rs/10, and therefore sinφ0 ≅ 26.4°. In the toroidal knuckle rφ = Rt and rϑ = r/sin φ."
- "The torispherical profile exhibits continuity of the tangent and of the curvature radius rϑ at the sphere-to-torus and torus-to-cylinder transition points, but discontinuity of the curvature radius rφ, which varies at the first point from Rs to Rt, and at the second point from Rt to infinity. As a consequence, the meridional membrane force Nφ is continuous, while the circumferential membrane force Nϑ is discontinuous. As in the case of an elliptical head (Fig. 16) where the ratio between the major and minor semi-axes exceed √2, in a torispherical head, circumferential compressive hoop stresses are also generated."

**Quoted from Jawad**
- 2:1-equivalent head: "a spherical segment with R = 0.9D and a knuckle with r = 0.17D where D is the base diameter of the head".
- F&D head: "with R = D and a knuckle section with r = 0.06D".

**Knuckle formulas (my calc**, from the quoted Eqs. (9)-(10) or Jawad (1.16)-(1.17) with rφ = Rt)
- r2 = rϑ = Rt + (Rc − Rt)/sin φ for φ0 ≤ φ ≤ 90°, where sin φ0 = (Rc − Rt)/(Rs − Rt).
- Knuckle: σφ = p r2/(2t), σϑ = (p r2/t)(1 − r2/(2Rt)).
- Crown: σ = pRs/(2t) in both directions.
- At the crown/knuckle junction (r2 = Rs), σϑ jumps from pRs/(2t) to (pRs/t)(1 − Rs/(2Rt)); σφ is continuous.
- At the knuckle/cylinder junction, σϑ = (pRc/t)(1 − Rc/(2Rt)) on the knuckle side and pRc/t in the cylinder.
- Check: CERN proportions give φ0 = asin(0.8/1.8) = 26.39°. This matches "26.4°" (the source writes "sinφ0 ≅ 26.4°" for φ0).
- No public source found states the explicit knuckle formula with a worked torispherical example (NOT CONFIRMED). The numbers below are mine.

**Worked numbers (my calc)**: mid-surface D = 1000 mm, t = 10 mm, p = 1 MPa. Each cell is σφ / σϑ in MPa.

| Head | φ0 | Crown | Knuckle at crown junction | Mid-knuckle | Knuckle at cylinder | Cylinder |
|---|---|---|---|---|---|---|
| R = 0.9D, r = 0.17D | 26.876° | 45 / 45 | 45 / −148.235 | 27.865 / −35.616 | 25 / −23.529 | 25 / 50 |
| F&D, R = D, r = 0.06D | 27.910° | 50 / 50 | 50 / −733.333 | 28.678 / −216.787 | 25 / −158.333 | 25 / 50 |
| CERN, Rs = 2Rc, Rt = Rs/10 | 26.388° | 50 / 50 | 50 / −400 | 28.534 / −105.769 | 25 / −75 | 25 / 50 |

**Test note**
- Knuckle values are membrane-only; a shell FE model shows bending near both junctions.
- For torispherical heads, compare FE with the closed form only at the crown centre and in the cylinder away from the head.
- For a check along the whole meridian, use the ellipsoid: either a complete ellipsoid of revolution, or a head with the membrane edge load Nϕ = pa/2 applied at the equator and radially free.

### 6.3 FE head benchmark with a published target: NAFEMS LE7 (cylinder with hemispherical head)

**Sources**
- Abaqus Benchmarks 4.2.7: https://ceae-server.colorado.edu/v2016/books/bmk/ch04s02anf07.html
- Deck: https://ceae-server.colorado.edu/v2016/books/eif/nle7xa3c.inp

**Definition and target**
- "Thin-walled pressure vessel."
- "Linear elastic, Young's modulus = 210 GPa, Poisson's ratio = 0.3"
- "Uniform internal pressure of 1.0 MPa."
- "Test LE7 from NAFEMS Publication TNSB, Rev. 3"
- "Target solution: Axial stress, [σ] 25.9 MPa on the outer surface at point D."
- Abaqus: "SAX2 (Abaqus/Standard) | 26.034 MPa (+0.67%) | 25.878 MPa (+0.07%)"; SAX1 25.6 / 25.7 MPa.

**Geometry from the deck**
- Hemisphere of mid-surface radius 1.0 m centred at (0, 1.5) ("1, 0., 2.5", "41,1.,1.5"); cylinder down to z = 0 ("77,1.,0.").
- "*SHELL SECTION … 0.025"; BCs "1,1 / 1,6 / 77,2".
- Point D is inferred to be node "49,1.,1.4034", shared by output elements 12 and 13. The figure was not readable (NOT CONFIRMED).

**Check (my calc)**, classical equal-thickness hemisphere-cylinder junction:
- M0 = 0, Q0 = p/(8λ), with λ = [3(1−ν²)/(R²t²)]^¼ = 8.1296 m⁻¹.
- At x_D = 0.0966 m, λx = 0.785 ≈ π/4 (maximum moment).
- Axial membrane 20.000 + bending 5.854 = **25.854 MPa** on the outer surface, against the target 25.9.

---

## 7. Elastic-plastic large-deflection benchmark

I re-opened the Abaqus 3.2.14 page, Ansys VM198 and LS-DYNA BENCHMARK-003 myself to confirm the quotes below, and recomputed the VM198 rotation history independently (same numbers).

### 7.1 RECOMMENDED: Abaqus Benchmarks 3.2.14 "Cylinder under internal pressure" (finite-strain elastic-perfectly-plastic thick cylinder; exact Prager-Hodge solution)

**Sources**
- https://ceae-server.colorado.edu/v2016/books/bmk/ch03s02ach187.html (equations as images bmk_eqn01686-01688.gif, read)
- Same text with the equations as text: https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-cylinderunderpress.htm
- Decks: https://ceae-server.colorado.edu/v2016/books/eif/cylinderunderpress_cax8h.inp , ..._cpe8h.inp , ..._cax4h.inp (16 decks: CAX4/4H/4I/4IH, CAX8/8H, CAXA, CPE4/4H/4I/4IH, CPE8/8H)
- Reference: "Prager, W., and P. G. Hodge, Theory of Perfectly Plastic Solids, John Wiley and Sons, New York, 1951." (book, not opened)

**Why it qualifies**
- "It consists of a cylinder made of elastic-plastic material, subjected to internal pressure, under plane strain conditions. In this case the example is used as an elementary verification of the finite-strain, elastic-plastic capability in Abaqus. For this purpose a large change in the cylinder's inner radius (a factor of three) is prescribed."
- The pressure falls from 1.386k to 0.288k as the bore grows to 3a0 (my calc below).

**Geometry and BCs**
- "The cylinder is assumed to be stress-free, with an inside radius of 254 mm (10 in) and an outside radius of 508 mm (20 in)."
- Symmetry about the z = constant faces (axisymmetric case) or the θ = constant faces (plane strain, local coordinate system).
- Axisymmetric deck: CAX8H, r = 10-20 in, z = 0-2 in, five 8-node elements through the wall, uz = 0 on both z faces.
- Plane-strain deck: a "5-DEGREE SECTOR" with *TRANSFORM on the side faces.

**Material**
- "The cylinder is assumed to be made of an elastic, perfectly plastic, Mises material, with the following properties: Young's modulus 207 GPa (30 × 10^6 lb/in²); Poisson's ratio 0.3; Yield stress in pure tension 207 MPa (30 × 10^3 lb/in²)".
- Decks: "*ELASTIC 30.E6,.3", "*PLASTIC 30000.,".

**Loading**
- "Another approach, followed here, is to load the cylinder by prescribing the radial displacement at the innermost nodes. The pressure is then computed from the reaction forces conjugate to these prescribed radial displacements."
- "The cylinder is expanded to three times its initial radius in a small number of increments."
- Decks: "*STEP,NLGEOM,INC=50", "*STATIC 0.1 , 1.0", "BORE,1,1,20." (u_r = 20 in, so a = 3a0).

**Published exact solution**
- "As the strains are so large, the results should compare very closely with the exact, rigid-plastic solution of Prager and Hodge (1951). That exact solution gives the stresses as follows:"
  - σr/k = ln[((r0/a0)² + (a/a0)² − 1)/((b0/a0)² + (a/a0)² − 1)]
  - σθ/k = σr/k + 2
  - σz/k = σr/k + 1
  - (equation images; the uclouvain text layer reads "σr/k=ln[((r0a0)2+(aa0)2-1)/((b0a0)2+(aa0)2-1)],")
- "where k is the yield stress in pure shear (1/√3 times the yield stress in pure tension); a0 is the initial inside radius; b0 is the initial outside radius; r0 is the radius, in the initial configuration, of the material point at which the stresses are being calculated; and a is the current value of the inside radius."
- The pressure is p = −σr at r0 = a0.

**Targets (my calc from the published formula)**: b0/a0 = 2, k = 207/√3 = 119.512 MPa (17,320.5 psi)

| a/a0 | u_r inner (mm) | p/k | p (MPa) | p (psi, deck) | σr/k at r0/a0 = 1.5 | σr (MPa) at r0/a0 = 1.5 |
|---|---|---|---|---|---|---|
| 1.0 (limit) | 0 | 1.38629 | 165.68 | 24,011 | −0.57536 | −68.76 |
| 1.2 | 50.8 | 1.12601 | 134.57 | 19,503 | −0.50111 | −59.89 |
| 1.4 | 101.6 | 0.92846 | 110.96 | 16,081 | −0.43513 | −52.00 |
| 1.7 | 177.8 | 0.71200 | 85.09 | 12,332 | −0.35256 | −42.14 |
| 2.0 | 254.0 | 0.55962 | 66.88 | 9,693 | −0.28768 | −34.38 |
| 2.5 | 381.0 | 0.39204 | 46.85 | 6,790 | −0.20972 | −25.06 |
| 3.0 | 508.0 | 0.28768 | 34.38 | 4,983 | −0.15763 | −18.84 |

- The a/a0 = 1 row equals the small-strain limit pressure 2k·ln(b0/a0).
- Independent derivation (my calc): incompressible plastic flow r² − a² = r0² − a0², plane-strain Mises σθ − σr = 2k and equilibrium give σr = k·ln[(r0² − a0² + a²)/(b0² − a0² + a²)]. This is identical to the printed formula.
- Use a/a0 ≥ 1.2 for comparisons. The rigid-plastic curve omits the elastic rise (strain about 0.1-0.3 %); the elastic correction is of order σy/E = 0.1 %.

**Published FE results**: figures only.
- Figures 3.2.14-2 to -5 (e.g. https://ceae-server.colorado.edu/v2016/books/bmk/graphics/sxmintpresscyl-asym-pvr-nls.png) plot p/k and σr/k(r0/a0 = 1.5) against a/a0.
- Quotes:
  - "All of the axisymmetric models agree very closely with the exact solution with the exception of that using the fully integrated 8-node (CAX8) element."
  - "The pure displacement 8-node elements (CAX8 and CPE8) give poor results because the strains are calculated directly from the interpolation functions at each integration point, and the incompressibility requirement causes a severe oscillation in the mean pressure stress throughout each element."
- No numeric FE table is printed (NOT CONFIRMED as numbers).

**Test notes for B4**
- CalculiX and FEniCSx both need a locking-free formulation (reduced integration, u-p mixed or F-bar). Fully integrated quadratic displacement elements are the documented failure case.
- Recover p as |ΣRF_r| over the current inner area of the modelled segment.
- Compare p/k and σr/k(r0/a0 = 1.5) at a/a0 = 1.2-3.0 within about 2 %.

### 7.2 Alternate A: Ansys VM198 "Large Strain In-plane Torsion Test" (bilinear isotropic hardening)

**Sources**
- https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM198.html ; listing Hlp_V_VM198TXT.html
- Reference: Nagtegaal & De Jong, IJNME 17, 1981, pp. 15-41 (paywalled, not opened)

**Problem**: "A hollow, thick-walled, long cylinder made of an elastoplastic material is under an in-plane torsional loading which causes the inner surface of the cylinder to undergo a rotation of 60°. Find the maximum shear stress (τ max ) developed at the inner surface at the end of loading."

**Data**
- "E = 7200 psi", "μ = 0.33" (Poisson's ratio), "σ yp = 10 psi", "E T = 40 psi", "R 1 = 10 in", "R 2 = 20 in", "Θ = 60°".
- Listing: "TB,PLAS,1,,,BISO", "D,ALL,ALL ! CLAMP OUTER SURFACE", "NLGEOM,ON".

**Targets** (psi)

| Case | Target | MAPDL | Ratio |
|---|---|---|---|
| PLANE182 | −48.0 | −46.5 | 0.969 |
| PLANE183 | −48.0 | −45.9 | 0.956 |
| SOLID185 | −48.0 | −46.3 | 0.964 |
| PLANE182 torsion | −48.0 | −46.4 | 0.967 |
| PLANE183 torsion | −48.0 | −47.4 | 0.987 |
| SOLID185 via MAP2DTO3D | −48.0 | −47.0 | 0.979 |
| SOLID186 via MAP2DTO3D | −48.0 | −47.4 | 0.987 |

**Check (my calc)**
- Circular shear has τ(r)·r² constant. Local simple shear γ = r·dφ/dr. J2 linear hardening: H = E·ET/(E − ET) = 40.2235 psi, G = 2706.8 psi.
- Solving ∫ γ(τi R1²/r²)/r dr = π/3 gives τi = **47.88 psi**, against the target 48.0. I solved it twice independently.

| φi | 12° | 24° | 36° | 48° | 60° |
|---|---|---|---|---|---|
| τi (psi) | 17.84 | 25.52 | 32.97 | 40.43 | 47.88 |

- At the inner surface ε̄p = 1.81 (γp = 3.14), i.e. very large strain.
- Test note: drive the inner face by a rigid rotation and take τi from the reaction torque, τi = T/(2πR1²·t).
- How the reference obtained −48 is NOT CONFIRMED.

### 7.3 Alternate B: elastic-perfectly-plastic cantilever under a pure end moment (Ansys VM-LSDYNA-BENCHMARK-003, after Tayyar 2016), closed form

**Source**: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-benchmark-003.html. Reference "Tayyar, G. (2016) ... Sadhana, 41 (4), 451–458." (paper not opened; ias.ac.in returned 403)

**Quotes**
- "A linearly elastic to perfectly plastic isotropic material model was used for the beam, with a Young's modulus (E) of 200 GPa, Poisson's ratio of 0.3, and Yield Stress (σ 0 ) of 1,300 MPa. A pure moment is applied to the free end such that the moment axis is parallel to the beam width."
- "L = 50 mm b = 3 mm h = 5 mm", "M = 22000 Nmm".
- "the applied moment was selected to be 22,000 Nmm, ... Therefore, the beam projective length l = 49.52 mm and the beam deflection δ = 5.982 mm."
- Table: "Projective length | –0.4769 | –0.4769 | 0.0" and "Beam deflection | –5.967 | –5.967 | 0.0" (the "Target" column repeats the LS-DYNA values).

**Closed form (my calc)**
- Me = σ0bh²/6 = 16,250 N·mm, κe = 2σ0/(Eh) = 0.0026 /mm; for M ≥ Me, M = 1.5Me(1 − (κe/κ)²/3).
- The moment is uniform, so the beam deforms into a circular arc: l = sin(κL)/κ, δ = (1 − cos κL)/κ.
- At 22,000 N·mm: κ = 0.004809 /mm, κL = 0.2404 rad, l = **49.5196 mm**, δ = **5.9823 mm**. This reproduces the page text.
- The table's −0.4769 is the end x-displacement (l − L = −0.4804 exact) and −5.967 the deflection. So the page is self-consistent: LS-DYNA is −0.7 % and −0.25 % from the closed form.
- This corrects the "inconsistent" flag in docs/research_benchmarks.md §5.3. That file is not edited here.
- Rotation-controlled extension (my calc, not published):

| θ (rad) | M (N·mm) | l (mm) | δ (mm) |
|---|---|---|---|
| 0.2404 | 21,999 | 49.520 | 5.981 |
| 0.5 | 23,825.8 | 47.943 | 12.242 |
| 1.0 | 24,237.7 | 42.074 | 22.985 |

- Plane Euler-Bernoulli theory; a 3D solid will differ slightly (ν, anticlastic effects). The size of that difference is NOT CONFIRMED.

### 7.4 Alternate C (weak): Code_Aster SSNV231, hollow sphere under internal pressure, large strain

**Source**: https://ericca.uqtr.ca/fr14.4/man_v/v6/v6.04.231.pdf (university mirror of the GNU FDL Code_Aster document; the code-aster.org URL returned 404)

**Quotes** (Greek letters restored in brackets)
- "On considère une sphère creuse de rayon externe 1 m et de rayon interne 0.2 m ."
- "Le matériau a un comportement élastoplastique parfaitement plastique." "E=200 000 MPa", "[ν]=0.3", "[σ]y=150 MPa".
- "On applique une pression interne jusqu'à atteindre la plastification entière de la sphère."

**Reference values, modélisation D (AXIS, 100 QUAD8, SIMO_MIEHE)**
- tr σ at the innermost Gauss point −1034318375.2 Pa and at the outermost +284142728.1 Pa (tolerance 0.2 %).
- Cumulated plastic strain 0.13814566168 (32 %) and 5.8228400148e-5 (46 %).

**Gaps**: the Gauss-point radii and the final imposed displacement are not printed (NOT CONFIRMED). Usable only by re-implementing the analytic solution.

### 7.5 Checked and not suitable
- NAFEMS NNB NL1-NL7 (Abaqus 4.6, https://ceae-server.colorado.edu/v2016/books/bmk/ch04s06.html): NL2 is small-strain plasticity; NL4-NL7 are elastic.
- NAFEMS 3DNLG-8/-10: "The published results of this problem were obtained with Abaqus" (code-to-code).
- Abaqus 1.18.3 and 3.2.16: no deflection targets / figures only.
- NAFEMS R0009 survey items B6, B22, B26, S25 (https://www.nafems.org/publications/pubguide/benchmarks/page6/): named only. No public page quoting their numbers was found (NOT CONFIRMED).

---

## 8. Summary table

| Topic | Benchmark chosen | Key numbers | Source |
|---|---|---|---|
| 1 Harmonic | NAFEMS R0016 Test 5H, deep SS beam 10 m, 2x2 m, E 200 GPa, ν 0.3, ρ 8000, q0 = 1 MN/m, ζ 2 % (+ 13H, 21H) | Peak u_y 13.45 mm, σ 241.9 N/mm², f 42.65 Hz. 13H: 45.42 mm, stress 30.03 vs 35.08 (conflict; my calc 32.03). 21H: 58.33 mm, 800.8 N/mm², 45.90 Hz. Timoshenko my calc 13.487 mm / 242.5 / 42.645 Hz | ceae-server.colorado.edu/v2016/books/bmk/ch04s05anf27.html (+anf31, anf35, decks); help.altair.com OS-V 0300/0340/0370 |
| 1 Harmonic (closed form) | Damped SDOF (MIT 2.003J L21 formula) = Ansys VM86/VM87; SS Euler-Bernoulli modal sum (MIT 16.20 Unit 23); exact 3-DOF rod (Abaqus 1.4.9) | VM86: 0.0833 in, −90°. Rod at f1, 10 % damping: ξ1 = 62.2, −90°; element-1 stress 15.50 | ansyshelp …/Hlp_V_VM86.html; ocw.mit.edu (2.003J lec21, 16.20 unit23); ceae-server …/ch01s04ach45.html |
| 2 Random | NAFEMS 5R (Ansys VM19, Abaqus, Altair) + 13R/21R (VM203) | 5R: 180.90 mm²/Hz, 58515.6 (N/mm²)²/Hz at 42.65 Hz. 13R: 2063.20 / 1025.44 at 2.377 Hz. 21R: 3401.81 / 641200 at 45.90 Hz | ansyshelp …/Hlp_V_VM19.html, Hlp_V_VM203.html; ceae-server …/ch04s05anf29/anf33/anf37 |
| 2 Random (RMS, base input) | Ansys VM68 2-DOF, base PSD 0.1 g²/Hz 10-100 Hz, 2 % damping; Miles' equation | 1σ relative acceleration 9.059 g (m1), 10.63 g (m2), my calc 9.059 / 10.633. Miles G_RMS = sqrt(π/2·fn·Q·ASD), exact factor (1+4ζ²) | ansyshelp …/Hlp_V_VM68.html; vibrationdata.com Simmons_MilesEquation.pdf (NASA GSFC 2001), Miles.pdf (Irvine) |
| 3 Response spectrum | Abaqus 1.4.9 rod, flat S_d = 1.7411 (2 %), ABS / SRSS exact; CQC my calc; Biggs SS beam (VM70); Wilson CQC ρ table; VM212 DDAM | Rod tip u: ABS 2.902, SRSS 2.248 (CQC 2.2465 my calc). Biggs: f 6.0979 Hz, δ 0.56 in, σ 20,158 psi. Wilson ρ12 = 0.998, ρ45 = 0.186 at ζ = 5 %. VM212: D = 2316 / 8133 in/s², mode coeff 0.1931 / 0.0218 | ceae-server …/ch01s04ach45.html; ansyshelp …/Hlp_V_VM70.html, Hlp_V_VM212.html; edwilson.org Ch. 15 |
| 4 Rotor | Nelson-McVaugh rotor, isotropic bearings 4.378e7 N/m, disk 1.401 kg (Ansys VM247, Altair OS-V 1000); cross-coupled VM254 | Slope-1 whirl 15470 / 17159 / 46612 / 49983 / 64752 / 96547 rpm. 4X critical spin 4015 / 4120.25 / 11989.25 / 12200 / 18184.25 / 20162.25 rpm. VM254 at 100k rpm 10747 / 19665 / 39077 / 47549 cpm | ansyshelp …/Hlp_V_VM247.html (+TXT), Hlp_V_VM254.html; help.altair.com OS-V 1000/1010 |
| 4 Rotor (second, + closed form) | Friswell 2010 Ex. 5.9.1 via ROSS (1.5 m x 50 mm shaft, 2 disks, 1 MN/m); Jeffcott NASA CR-2083 Ex. I | 0 rpm 86.66 (x2) / 274.31 (x2) / 716.78 rad/s. 4000 rpm 85.39 / 87.80 / 251.78 / 294.71 / 600.18 rad/s (650.41 = torsional). Jeffcott K2 = 250,000 lb/in, ωc = 1,000 rad/s (9,550 rpm), A = 10.0 | ross.readthedocs.io/en/latest/validation.html; ntrs.nasa.gov 19720020849 |
| 5 Thermal contact | Ansys VM23 two blocks, conductance 100 W/°C per contact element (= 2000 W/m²°C), exact 1-D series; Lienhard §2.3 / Prob. 2.30; CalculiX \*GAP CONDUCTANCE syntax | VM23: T_A2 539.0 °C, Q 2439.0 W (600 °C); 636.6 °C, 8536.6 W (850 °C); Q = 0 when cooled. Lienhard: h_c = 8,122 W/m²K. CCX data line "conductance, pressure, temperature", unit energy/(time·area·temperature), penalty contact only | ansyshelp …/Hlp_V_VM23.html; ahtt.mit.edu AHTTv600.pdf; dhondt.de ccx_2.24.pdf |
| 6 Head membrane stresses | Ellipsoid: Jawad Ch. 1 Eqs. 1.16-1.22 + Ex. 1.4; torisphere: Scapin (CERN CAS, arXiv) + my-calc knuckle formulas; NAFEMS LE7 | Apex σ = pa²/(2bt). Equator σϕ = pa/2t, σθ = (pa/t)(1 − a²/2b²). Ex. 1.4 (a 30 in, b 15 in, 500 psi): t = 0.75 in, apex 20,000 psi, equator hoop −20,000 psi (my calc). Torisphere hoop jump pRs/2t → (pRs/t)(1 − Rs/2Rt). LE7 25.9 MPa (my calc 25.854) | catalogimages.wiley.com 9781119259282.excerpt.pdf; arxiv.org/pdf/2604.05810; ceae-server …/ch04s02anf07.html |
| 7 Elastic-plastic large deflection | Abaqus 3.2.14 thick cylinder a0 254, b0 508 mm, E 207 GPa, ν 0.3, σy 207 MPa (EPP Mises), bore expanded 3x, exact Prager-Hodge | p/k = ln[((b0/a0)²+(a/a0)²−1)/(a/a0)²] = 1.1260 / 0.9285 / 0.5596 / 0.2877 at a/a0 = 1.2 / 1.4 / 2 / 3; σr/k(r0/a0 = 1.5) = −0.1576 at a/a0 = 3 (my calc from the published formula) | ceae-server.colorado.edu/v2016/books/bmk/ch03s02ach187.html (+ decks) |
| 7 (alternates) | Ansys VM198 large-strain torsion (bilinear hardening); EPP cantilever under end moment (LS-DYNA BENCHMARK-003 / Tayyar) | VM198 τmax −48.0 psi (my calc 47.88). Cantilever: l = 49.52 mm, δ = 5.982 mm at M = 22,000 N·mm (my calc 49.5196 / 5.9823) | ansyshelp …/Hlp_V_VM198.html; …/lsdyna_vm/vm-lsdyna-benchmark-003.html |

---

## Appendix A. Sources tried that could not be read (or were dropped)

- **docs.software.vt.edu** (Abaqus 2024 mirror): HTTP 403 in the earlier research. The ceae-server.colorado.edu mirror was used instead.
- **abaqus.uclouvain.be**: curl TLS handshake failure (exit 35, not a block). Its text was read with WebFetch for 7.1; the Colorado mirror was used elsewhere.
- **femci.gsfc.nasa.gov**: the Miles poster URL now redirects to a NASA landing page. A copy of the same poster on vibrationdata.com was used.
- **NTRS 19920021744** (R. N. Miles, NASA grant report): opened but about fatigue, not the RMS formula. Discarded and deleted.
- **idecad.atlassian.net** (2D modal response-spectrum example): page renders empty without JavaScript. Dropped.
- **CSI SAP2000 verification Example 1-024** (CQC/SRSS/ABS): only on Scribd / SlideShare, not on an official public page. Not used.
- **faculty.uml.edu SDOF lecture PDF**: HTTP 404.
- **help.solidworks.com** NAFEMS pages: HTTP 403 "Access Denied" to curl (topic 7). Its 13H stress value 35.08 is known only through a search summary; SimSolid prints the same 35.08.
- **ias.ac.in** (Tayyar 2016 full text) and **mdpi.com** (elastoplastic cantilever paper): HTTP 403. Dropped.
- **code-aster.org** v6.04.231 PDF: HTTP 404. The ericca.uqtr.ca GNU FDL mirror was used.
- **malamute.inl.gov** thermal contact verification: HTTP 403 Cloudflare bot check. Dropped.
- **danotes.mech.uwa.edu.au** (Wright, "Thin Shells of Revolution - Heads"): HTTP 525 then Cloudflare. The Cambridge mirror does not resolve. Dropped.
- **apps.dtic.mil** AD0242794 and **core.ac.uk** downloads: HTTP 403. **eprints.nottingham.ac.uk** 13321 and an LBL torispherical-head PDF: HTTP 404.
- **Not opened (books or paywalled papers)**: NAFEMS R0016 itself; Nelson & McVaugh 1976; Zorzi & Nelson; Friswell et al. 2010 (values via ROSS only); Lalanne & Ferraris (no public numeric example found); J. S. Rao (values via COMSOL only); Wilson, Der Kiureghian & Bayo 1981; Biggs 1964; Thomson 1965; Vierck 1979; Prager & Hodge 1951; Nagtegaal & De Jong 1981; Biswas & Duff 1978.
- No downloaded file showed a licensee name. No standard (ASME, NAFEMS) was downloaded.

## Appendix B. Checks I ran (my calc), 2026-12-10

All with numpy/scipy in scratch scripts (not part of the repository):
- 5H Timoshenko modal sum (κ = 0.85): 42.645 Hz, 13.487 mm, 242.51 N/mm². Euler-Bernoulli: 45.345 Hz, 12.254 mm, 241.89.
- 13H Kirchhoff: 2.3767 Hz, 45.434 mm, 32.03 N/mm². 21H Mindlin (κ = 5/6): 45.911 Hz, 59.994 mm, 801.4 N/mm².
- Rayleigh-damping checks: 5H 0.0200 at 42.65 Hz; 13H 0.0200 at 2.377 Hz; 21H 0.0200 at 45.90 Hz.
- VM86 / VM87: 0.08333 in, −90°.
- Abaqus 1.4.9 rod:
  - eigen / participation reproduced
  - RSA ABS / SRSS reproduced; CQC 1.2324 / 1.8805 / 2.2465
  - steady state reproduced
  - random PSD at 0.1 reproduced exactly; RMS 1.7 % below Abaqus (integration grid)
- VM68: 20.572 / 64.885 Hz; 9.059 / 10.633 g.
- Biggs beam: 6.0979 Hz, Γ1 = 1.27324, 0.5602 in, 20,159 psi.
- Wilson Table 15.1 reproduced (ρ35 0.179 vs printed 0.180).
- VM212 DDAM: D = 2316 (6g floor) and 8132.8 in/s², mode coefficients 0.1931 / 0.0218.
- Miles example 7.927 g.
- Rotor, heads, contact and plasticity checks: see the (my calc) notes in sections 4-7. Those were computed in this research by parallel passes and spot-checked: VM198 τ was solved twice independently, giving 47.88 psi; the cylinder p/k formula was re-evaluated by hand.
