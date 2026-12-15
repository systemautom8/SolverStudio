# Research sources: electronic thermals feature

Purpose: cited formulas, constants, and benchmark numbers for the planned "electronic thermals" feature (PCB effective conductivity, thermal vias, fins, spreading resistance, 2R package model, convection correlations, air properties, cavity benchmark, OpenFOAM and Elmer set-up keywords).

Date read for every entry: **2026-12-13**.

Rules followed:
- Every quote was copied from the page or PDF at the URL given.
- No web archive or cache copies were used. No paywalled standards (JEDEC, ASTM, ISO) were opened.
- Sites that refused automated reading were dropped and are listed in the final table.

How PDF text was read:
- Many PDFs were read from their text layer.
- In the Muzychka/Yovanovich PDFs, maths symbols in the text layer use Symbol-font codes. For example, "5" means "=", "1" means "+", "2" means "−", "l" means λ, "d" means δ, "b" means β, "f" means φ, "p" means π, "A(...)" means a square root, and "@ #" means "[ ]".
- These equations are marked **"equation transcribed"**: the symbols were mapped back and checked against the surrounding text.
- Where equations exist only as images, the page was rendered and read. These are also marked "equation transcribed".

Not verified here:
- The fetch tool sometimes summarises pages. Where a quote came back through that tool and not from the PDF text layer, this is noted.
- Lines marked "(my calculation)" were computed in this session. They are not quotes from the source.

---

## 1. Effective conductivity of a layered PCB (in-plane parallel, through-plane series, copper coverage)

**Source:** J.R. Culham, P. Teertstra, M.M. Yovanovich, "The Role of Spreading Resistance on Effective Conductivity in Laminated Substrates", Microelectronics Heat Transfer Laboratory, University of Waterloo (MHTL report 00-3; the PDF gives no year on its title page, and the file name suggests 2000).
**URL:** https://uwaterloo.ca/microelectronics-heat-transfer-laboratory/sites/default/files/uploads/documents/circuit_board-mhtl00-3.pdf
**Date read:** 2026-12-13

**Quotes:**
> "Given a simple laminated structure shown in Fig. 1, the cross-plane and in-plane conductivities can be calculated as follows:"
> "• cross-plane conductivity  k_s = Σ_{i=1}^{N} t_i / Σ_{i=1}^{N} (t_i / k_i)   (1)"
> "• in-plane conductivity  k_p = Σ_{i=1}^{N} k_i · t_i / Σ_{i=1}^{N} t_i   (2)"
(equation transcribed from the PDF text layer)

> "This is generally not the case in PCBs where the ratio between the effective conductivity, based on the parallel and series paths, is typically of order 25:1 or greater."

> "The geometric mean, (k_s · k_p)^(1/2), provides a more neutral estimate of the two limiting values of effective conductivity and is generally taken as the preferred averaging scheme for multidirectional heat flow in laminated substrates." (equation transcribed)

> "Methods used to calculate effective conductivity that are based solely on these series/parallel resistive networks must be restricted to applications where boundary conditions are uniformly applied and all intrinsic resistances including the spreading resistance can be neglected."

**Numbers given:** Table 1, "Default Configuration for Test Coupon", lists each layer as material, thickness (mm), and conductivity (W/mK):

| Layer | Material | Thickness (mm) | Conductivity (W/mK) |
|---|---|---|---|
| 1 | FR4 | 0.5263 | 0.4 |
| 2 | Copper | 0.0356 | 400 |
| 3 | FR4 | 0.5263 | 0.4 |
| 4 | Copper | 0.0356 | 400 |
| 5 | FR4 | 0.5263 | 0.4 |

Table 2, "Calculated Values of Bulk Conductivity" (W/mK): "in-plane 17.62", "cross-plane 0.42", "arithmetic mean 9.02", "geometric mean 2.71", "harmonic mean 0.82".

**Copper coverage, k_layer = f·k_cu + (1−f)·k_dielectric:** **NOT FOUND verbatim.**
- Electronics Cooling, "Conduction heat transfer in a printed circuit board" (May 1998) likely contains it. A search-engine snippet showed "k_i = f_i k_Cu, where f_i is the fractional coverage of copper in that layer". That article is at https://www.electronics-cooling.com/1998/05/conduction-heat-transfer-in-a-printed-circuit-board/, but electronics-cooling.com refused every fetch with an SSL WRONG_VERSION_NUMBER error, so it was not read and is not quoted here.
- Ansys Icepak PCB macro help (https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/ice_ug/ice_ug_sec_macro_pcb.html) has its equations as images. The fetch tool returned the text: "kcu is the conductivity of the copper in the PCB (Ansys Icepak always uses a value of 400 W/m-K for this macro)" and "ksubs is the conductivity of the substrate in the PCB (Ansys Icepak always uses a value of 0.2 W/m-K for this macro)".
- Autodesk CFD help (https://help.autodesk.com/cloudhelp/2023/ENU/SimCFD-UsersGuide/files/GUID-F2005159-4389-47A4-BDD0-A773109EAA15.htm) also has its equation only as an image. Its variable list (via the fetch tool) is "C = metal content", "E = coverage exponent".
- Altium (https://resources.altium.com/p/how-to-estimate-thermal-conductivity-of-a-pcb) shows the volume-weighted formula only as an image.

**Notes:**
- Eq. (1) is series (harmonic, cross-plane). Eq. (2) is parallel (thickness-weighted, in-plane). Both match the intended app model.
- The paper warns that series/parallel values alone ignore spreading resistance for discrete sources, so board temperatures can be mispredicted.
- The coverage-fraction rule must stay labelled as an unsourced modelling assumption until a readable source is found.

---

## 2. Thermal vias as an equivalent through-plane conductivity

**Source A:** Texas Instruments, "AN-2020 Thermal Design By Insight, Not Hindsight", SNVA419C (April 2010, revised April 2013).
**URL:** https://www.ti.com/lit/an/snva419c/snva419c.pdf
**Date read:** 2026-12-13

**Quotes:**
> "The thermal resistance of a via can be calculated using the following equation
> θVIA = (1/λCu × Length) / (π × [(radius)² − (radius – plating thickness)²])   (15)"
(equation transcribed from the rendered page)

> "where λCu = 4 W / cm K, the length is the thickness of the board (0.1561 cm typ), the radius is the radius of the drill hole (0.1524 cm typ), and the plating thickness = 0.0035 cm multiplied by the copper weight in ounces."

> Table 1: "θVIA 261 °C / W Thermal resistance of typical 12 mil via. Via length = 0.165 cm (65 mils), 0.5 ounce copper plating thickness = 0.00175 cm, drill hole radius = 6 mil (0.01524 cm), thermal conductivity of copper (λCu) = 4 W / (cm °C)"

> "The thermal resistance of this 4 x4 array would be approximately 261 / 16 = 16.3°C / W"

> "A typical 8 mil diameter plated closed via has a thermal resistance of 128°C / W. The thermal resistance of the 16 vias in parallel is 128 / 16 = 8°C / W."

> "The thermal resistance of a single via is reduced to 140°C / W, and for a 4 x 4 array the thermal resistance is only 8.75°C / W."

> "The thermal resistance of the via array using standard 12 mil vias is only 261 / 40 = 6.525°C / W."

Same note, Table 1:
> "θFR4 13.9 °C / W Vertical thermal resistance of FR-4 substrate. 1 cm square, FR-4 thickness = 0. 032 cm (12.6 mil), thermal conductivity of FR-4 (λFR4) = 0.0023 W / (cm °C)"
> "θCu 71.4 °C / W Lateral thermal resistance of copper plane. Length = 1 cm, width = 1 cm, 1 ounce copper thickness = 0.0035 cm, thermal conductivity of copper (λCu) = 4 W / (cm °C)"

**Source B:** Y. Shen, H. Wang, F. Blaabjerg, H. Zhao, T. Long, "Thermal Modeling and Design Optimization of PCB Vias and Pads", IEEE Trans. Power Electronics 35(1), 882–900 (2020). Accepted author manuscript.
**URL:** https://vbn.aau.dk/ws/files/335464153/Thermal_Modeling_and_Design_Optimization_of_PCB_Vias_and_Pads.pdf
**Date read:** 2026-12-13

**Quotes** (equation transcribed from the rendered page):
> "there are three vertical thermal paths for each via unit, i.e., the via filler, the via barrel, and the copper and flame retardant 4 (FR4) layers"
> "Θ_filler = t / (k_filler π(φ/2 − t_PTH)²),
> Θ_barrel = t / (k_Cu π t_PTH(φ − t_PTH)),
> Θ_Cu + Θ_FR4 = (N_Cu t_Cu / k_Cu + (t − N_Cu t_Cu)/k_FR4) × { 1/((φ + s)² − πφ²/4), Pattern I ; 1/(√3(φ + s)²/2 − πφ²/4), Pattern II }   (2)"
> "Θ_unit = Θ_filler || Θ_barrel || (Θ_Cu + Θ_FR4)"
> "m1 × n1 = floor[l/(φ + s)] × floor[w/(φ + s)] ≈ lw/[(φ + s)²], Pattern I" and "m2 × n2 ... ≈ 2lw/[√3(φ + s)²], Pattern II   (1)"
> "Pattern II can accommodate approximately 2/√3 − 1 = 15.5% more vias than Pattern I."

**Numbers given:**
- From A: θVIA = 261 °C/W for a 12 mil via, 0.5 oz plating, L = 0.165 cm. Also 128 °C/W (8 mil filled), 140 °C/W (1 oz plating), and the array figures 16.3, 8, 8.75 and 6.525 °C/W.
- From A: λCu = 4 W/(cm·K) = 400 W/m·K, and λFR4 = 0.0023 W/(cm·°C) = 0.23 W/m·K.

**Notes:**
- Neither source writes the area-fraction form k_z,eff = k_cu·A_cu/A + k_board·(1 − A_cu/A) verbatim. **That exact expression is NOT FOUND.**
- Both sources model the via barrel as a copper annulus in parallel with the laminate. Shen et al. Eq. (2) is exactly that parallel network per via cell.
- Shen's barrel area π t_PTH(φ − t_PTH) equals π(r_o² − r_i²) with r_o = φ/2 and r_i = φ/2 − t_PTH (my algebra).
- Dividing Θ_unit into t/(k·A_cell) gives the area-fraction k_z,eff (my derivation, not a quote).
- TI internal inconsistency: the text after Eq. (15) says "radius of the drill hole (0.1524 cm typ)", while Table 1 says "drill hole radius = 6 mil (0.01524 cm)". Check (my calculation): 0.165 / (4·π·(0.01524² − 0.01349²)) = 261.2 °C/W. So 0.01524 cm is the value consistent with 261 °C/W, and "0.1524" is a typo.

---

## 3. Straight rectangular fin with convection

**Source:** University of Mustansiriyah lecture notes, "Steady Two(-dimensional?) Heat Conduction", Chapter 3 (fin section; author not named in the extracted text).
**URL:** https://uomustansiriyah.edu.iq/media/lectures/5/5_2018_11_18!03_02_28_PM.pdf
**Date read:** 2026-12-13

**Quotes** (equation text from the PDF text layer; the convective-tip block was checked against the rendered page):
> "𝑄= 𝑚𝑘𝐴𝜃𝑜 , 𝑚2 = ℎ𝑝/𝑘𝐴" and "𝑄= √ℎ𝑝𝑘𝐴𝜃𝑜" (infinitely long fin)

> "2- Negligible Heat Loss from the Fin Tip (Insulated fin tip, 𝑸𝒇𝒊𝒏 𝒕𝒊𝒑= 0) … (T_x − T∞)/(T_o − T∞) = cosh[m(L−x)] / cosh(mL)" and "𝑄= √ℎ𝑝𝑘𝐴 𝜃𝑜 tanh (𝑚𝐿)"

> "at x = L  Q_cond,x=L = Q_conv,end face ;  −kA dT/dx = h_end A(T − T∞)
> (T_x − T∞)/(T_o − T∞) = [cosh[m(L − x)] + (h_end/mk) sinh[m(L − x)]] / [cosh(mL) + (h_end/mk) sinh[mL]]
> q = √(hpKA) θ_o [sinh[mL] + (h_e/mK) cosh[mL]] / [cosh[mL] + (h_e/mK) sinh[mL]]"
(equation transcribed)

> "Note: A practical way of accounting for the heat loss from the fin tip is to replace the fin length L in the relation for the insulated tip case by a corrected length defined as (Fig. 2–20) Corrected fin length: 𝐿𝐶= 𝐿+ 𝐴𝐶/𝑃"

> "Note: Using the proper relations for Ac and p, the corrected lengths for rectangular and cylindrical fins are easily determined to be 𝐿𝐶,𝑟𝑒𝑐𝑡𝑎𝑛𝑔𝑢𝑙𝑎𝑟 𝑓𝑖𝑛= 𝐿+ 𝑡/2 , 𝐿𝐶,𝑐𝑦𝑙𝑖𝑛𝑑𝑒𝑟𝑖𝑐𝑎𝑙 𝑓𝑖𝑛= 𝐿+ 𝐷/4 where t is the thickness of the rectangular fins and D is the diameter of the cylindrical fins."

> "Figure 2-20 Corrected fin length Lc is defined such that heat transfer from a fin of length Lc with insulated tip is equal to heat transfer from the actual fin of length L with convection at the fin tip."

> "𝜂𝑓𝑖𝑛= 𝑄𝑓𝑖𝑛 / 𝑄𝑓𝑖𝑛,𝑚𝑎𝑥" … "Case I: Infinitely Long Fin … 𝜂𝑓𝑖𝑛= 1/𝑚𝐿" … "Case2: Negligible Heat Loss from the Fin Tip (Insulated fin tip) … 𝜂𝑓𝑖𝑛= tanh (𝑚𝐿)/𝑚𝐿" … "Case3: Convection (or Combined Convection and Radiation) from Fin Tip 𝜂𝑓𝑖𝑛= tanh (𝑚𝐿𝑐)/𝑚𝐿𝑐"

**Supporting source:** MIT 16.Unified propulsion notes, section 18.2 (fins).
**URL:** https://web.mit.edu/16.unified/www/SPRING/propulsion/notes/node128.html
**Date read:** 2026-12-13

Quoted via the fetch tool (equation images rendered as LaTeX by the tool):
> "Q̇ / (√(kAhP) (T_0 − T_∞)) = tanh(mL)", with m² = hP/kA. The page states that one does not need fins with m much greater than 3.

**Numbers given:** no fin worked example in the Mustansiriyah pages read.

**Notes:**
- The tip temperature for the adiabatic tip follows at x = L: θ_L/θ_b = 1/cosh(mL). That is the quoted formula evaluated at x = L, not a separate quote.
- The notes use h_end for the tip coefficient, allowing it to differ from the side h.
- The 1-D fin model needs Bi = h(A/P)/k ≪ 1. This comes from the MIT page via the fetch tool: "Bi = h(A/P)/k ≪ 1".
- An NPTEL slide set at archive.nptel.ac.in has a full tip-condition table and an aluminium pot-handle example: m = 3.138, M = 8.325 W, q_f = 4.632 W, T(0.2 m) = 87.3 °C. It was read but is **not used as a source**, because its hostname is an "archive" server and the rule excludes archive copies. Its table also has a typo in case C.

---

## 4. Thermal spreading resistance: rectangular source on a rectangular flux channel

### 4(a) Exact Fourier-series solution

**Source 1:** Y.S. Muzychka, J.R. Culham, M.M. Yovanovich, "Thermal Spreading Resistance of Eccentric Heat Sources on Rectangular Flux Channels", J. Electronic Packaging 125 (June 2003) 178–185, DOI 10.1115/1.1568125.
**URL:** https://uwaterloo.ca/microelectronics-heat-transfer-laboratory/sites/default/files/uploads/documents/spreading_resistance_3-mhtl03-1.pdf
**Date read:** 2026-12-13

**Quotes** (all equations transcribed from the PDF text layer with symbol mapping):

> "R_T = R_1D + R_s   (1)  where R_s is the spreading resistance and R_1D is the one dimensional resistance of the system given by R_1D = t_1/(k_1 A_b) + 1/(h A_b)   (2)  where A_b = ab, and h is a heat transfer coefficient which may be a contact conductance or effective fin conductance."

> "The total thermal resistance is defined as R_T = (T̄_s − T_f)/Q   (3)  where T̄_s is the average source temperature given by T̄_s = (1/A_s) ∬_{A_s} T(x,y,0) dA_s   (4)"

> "within the heat source area, A_s = cd"

> "∂T/∂z|_{z=t1} = −(h/k_1)[T(x,y,t_1) − T_f]   (9)"

> "h_eff = 1/(A_b R_fins)   (10)"

> "θ(x,y,z) = A_0 + B_0 z + Σ_{m=1}^∞ cos(λx)[A_1 cosh(λz) + B_1 sinh(λz)] + Σ_{n=1}^∞ cos(δy)[A_2 cosh(δz) + B_2 sinh(δz)] + Σ_{m=1}^∞ Σ_{n=1}^∞ cos(λx)cos(δy)[A_3 cosh(βz) + B_3 sinh(βz)]   (16)  where λ = mπ/a, δ = nπ/b, and β = √(λ² + δ²)."

> "B_i = −φ(ζ) A_i  i = 1,2,3   (17)  where φ(ζ) = [ζ sinh(ζt_1) + h/k_1 cosh(ζt_1)] / [ζ cosh(ζt_1) + h/k_1 sinh(ζt_1)]   (18)  and ζ is replaced by λ, δ, or β, accordingly."

> "A_m = 2Q[sin(((2X_c + c)/2) λ_m) − sin(((2X_c − c)/2) λ_m)] / (a b c k_1 λ_m² φ(λ_m))   (20)"

> "A_n = 2Q[sin(((2Y_c + d)/2) δ_n) − sin(((2Y_c − d)/2) δ_n)] / (a b d k_1 δ_n² φ(δ_n))   (22)"

> "A_mn = 16Q cos(λ_m X_c) sin(½ λ_m c) cos(δ_n Y_c) sin(½ δ_n d) / (a b c d k_1 β_m,n λ_m δ_n φ(β_m,n))   (24)"

> "A_0 = (Q/ab)(t_1/k_1 + 1/h)   (25)  and  B_0 = −Q/(k_1 ab)   (26)"

> "θ̄ = θ̄_1D + 2 Σ_{m=1}^∞ A_m cos(λ_m X_c) sin(½λ_m c)/(λ_m c) + 2 Σ_{n=1}^∞ A_n cos(δ_n Y_c) sin(½δ_n d)/(δ_n d) + 4 Σ_{m=1}^∞ Σ_{n=1}^∞ A_mn cos(δ_n Y_c) sin(½δ_n d) cos(λ_m X_c) sin(½λ_m c)/(λ_m c δ_n d)   (27)  where θ̄_1D = (Q/ab)(t_1/k_1 + 1/h)   (28)"

> "R_T = θ̄/Q = R_1D + R_s   (29) … The thermal spreading resistance component is defined by the three series solution terms in Eq. (27)."

> "Since the spreading resistance is based upon the mean source temperature at the surface of the flux channel, it is not necessary to resolve the complete system of equations."

> Compound (two-layer) case: "φ(ζ) = [(αe^{4ζt_1} − e^{2ζt_1}) + ϱ(e^{2ζ(2t_1+t_2)} − αe^{2ζ(t_1+t_2)})] / [(αe^{4ζt_1} + e^{2ζt_1}) + ϱ(e^{2ζ(2t_1+t_2)} + αe^{2ζ(t_1+t_2)})]   (30)  where ϱ = (ζ + h/k_2)/(ζ − h/k_2) and α = (1 − κ)/(1 + κ) with κ = k_2/k_1" … "θ̄_1D = (Q/ab)(t_1/k_1 + t_2/k_2 + 1/h)   (31)" … "Equation (30) is merely the reciprocal of a similar expression reported in Yovanovich et al. [11]."

> "The coordinate system is based on the origin placed at the lower left corner of the plate, and each source is located using the coordinates of the centroid."

> "For N discrete heat sources, the surface temperature distribution is given by T(x,y,0) − T_f = Σ_{i=1}^N θ_i(x,y,0)   (37)"

> "For an edge source, the resistance is given by R_s = 2R, and for a corner heat source the total resistance is given by R_s = 4R, where R is the resistance of the system composed by mirroring the image(s) of the edge or corner heat sources to obtain a system with a central heat source."

> "Reasonable convergence with 50 terms is obtained for most problems."

> Nomenclature: "λ_m = eigenvalues, (mπ/a)", "δ_n = eigenvalues, (nπ/b)", "β_m,n = eigenvalues, ≡ √(λ_m² + δ_n²)", "X_c, Y_c = heat source centroid, m", "T̄_s = mean source temperature, K".

**Numbers given (worked cases, Maple V, 50 terms per sum):**

> Case 1(a): "a = 300 mm, b = 300 mm, t_1 = 10 mm, h = 10 W/m²K and k = 10 W/mK, with T_f = 25°C. Two heat sources having dimensions c = 25 mm and d = 25 mm each. The first source with a power of Q = 10 W is located at X_c = Y_c = 90 mm and the second having a power of Q = 15 W at X_c = Y_c = 210 mm."

Table 1 (°C):

| | T̂₁ | T̄₁ | T̂₂ | T̄₂ | T̄_b |
|---|---|---|---|---|---|
| Present | 84.97 | 80.56 | 108.43 | 101.81 | 53.06 |
| Culham [16] | 85.95 | 80.20 | 109.92 | 101.26 | 53.06 |

> Case 1(b): "a thin, t = 2 mm, highly conductive layer k = 350 W/mK, is added to the original substrate".

Table 2 (°C):

| | T̂₁ | T̄₁ | T̂₂ | T̄₂ | T̄_b |
|---|---|---|---|---|---|
| Present | 56.55 | 56.05 | 59.94 | 59.19 | 53.06 |
| Culham [16] | 56.63 | 56.03 | 60.08 | 59.16 | 53.06 |

> Case 2: "a = 50 mm, b = 50 mm, k = 150 W/mK, t = 10 mm, and an effective extended surface heat transfer coefficient h = 400 W/m²K".

Table 3 lists Q (W), c (mm), d (mm), X_c (mm), Y_c (mm) per source:
- Source 1: 10, 10, 10, 12.5, 12.5
- Source 2: 25, 10, 10, 37.5, 12.5
- Source 3: 20, 10, 10, 12.5, 37.5
- Source 4: 15, 10, 10, 37.5, 37.5

Table 4 (T̂, T̄ in °C):
- Source 1: 97.40, 96.85
- Source 2: 103.82, 102.33
- Source 3: 101.28, 100.10
- Source 4: 99.94, 99.07

> Case 3: "five square heat sources each having dimensions c = 20 mm by d = 20 mm and dissipating 5 W … arranged in the form of a cross in the center of a plate having dimensions a = 100 mm by b = 100 mm, thickness of t = 10 mm … k = 50 W/mK, while h = 50 W/m²K, and T_f = 25°C. The value of the maximum temperature at the center of the plate is found to be 80.61°C. The area weighted mean source temperature is found to be 78.87°C."

(T_f for Case 2 is not stated in the text read.)

**Source 2 (centred source, half-length notation):** M.M. Yovanovich, Y.S. Muzychka, J.R. Culham, "Spreading Resistance of Isoflux Rectangles and Strips on Compound Flux Channels", J. Thermophysics and Heat Transfer 13(4), Oct–Dec 1999, 495–500.
**URL:** https://uwaterloo.ca/microelectronics-heat-transfer-laboratory/sites/default/files/uploads/documents/spreading_resistance_3-mhtl99-2.pdf
**Date read:** 2026-12-13

**Quotes** (equations transcribed from the PDF text layer):

> Nomenclature: "a, b = half-lengths of source area, m" ; "c, d = half-lengths of flux channel, m" ; "δ = eigenvalues, (mπ/c)" ; "λ = eigenvalues, (nπ/d)" ; "β = eigenvalues, √(δ² + λ²)" ; "ψ = dimensionless spreading resistance, ≡ R_s k_1 L"

> "The heat source area can be rectangular having dimensions 2a by 2b or it may be a strip of width 2a, when 2b = 2d. The dimensions of the heat flux channel are 2c by 2d, as shown in Fig. 1. The lateral boundaries of the heat flux channel are adiabatic."

> "R_total = R_s + R_1D   (2)" ; "R_1D = t_1/k_1A + t_2/k_2A + 1/hA   (3)  The conduction area in Eq. (3) is A = 4cd. … A_s = 4ab is the heat source area."

> "The spreading resistance was obtained by means of the definition proposed by Mikic and Rohsenow: R_s = (T̄_source − T̄_contact plane)/Q   (11)" with "T̄_source = (1/4ab) ∫_{−a}^{a} ∫_{−b}^{b} T_1(x,y,0) dx dy   (12)" and "T̄_contact plane = (1/4cd) ∫_{−c}^{c} ∫_{−d}^{d} T_1(x,y,0) dx dy   (13)"

> "R_s = 1/(2a²cdk_1) Σ_{m=1}^∞ [sin²(aδ_m)/δ_m³] · φ(δ_m) + 1/(2b²cdk_1) Σ_{n=1}^∞ [sin²(bλ_n)/λ_n³] · φ(λ_n) + 1/(a²b²cdk_1) Σ_{m=1}^∞ Σ_{n=1}^∞ [sin²(aδ_m) sin²(bλ_n)/(δ_m² λ_n² β_m,n)] · φ(β_m,n)   (14)"

> "The eigenvalues are δ_m = mπ/c, λ_n = nπ/d, and β_m,n = √(δ_m² + λ_n²)."

> Finite isotropic channel: "φ(ζ) = [(e^{2ζt} + 1)ζ − (1 − e^{2ζt})Bi/L] / [(e^{2ζt} − 1)ζ + (1 + e^{2ζt})Bi/L]   (18)" with "Bi = hL/k_1".

> "When the relative thickness τ is sufficiently large, φ → 1, for the three basic solutions of Eq. (14)"

The 2003 paper repeats Eqs. (14) and (18) as its Eqs. (32)–(33), written with h/k_1 in place of Bi/L.

**Notes (important for the app):**
- **Centring and dimensions.**
  - 2003 general solution: full plate dimensions a × b, full source dimensions c × d, source centroid at (X_c, Y_c), origin at the lower-left corner, λ_m = mπ/a, δ_n = nπ/b. A centred source is X_c = a/2, Y_c = b/2.
  - 1999 central solution: half-lengths, with source 2a × 2b and channel 2c × 2d, origin at the centre, δ_m = mπ/c, λ_n = nπ/d.
  - The letters a, b, c, d swap meaning between the two papers. Do not mix them.
- **φ orientation.**
  - In the 2003 eccentric solution, φ(ζ) = (ζ sinh + h/k cosh)/(ζ cosh + h/k sinh) sits in the **denominator** of A_m, A_n, A_mn.
  - In the 1999 central solution, φ multiplies R_s. Its Eq. (18) reduces to (ζ cosh ζt + (h/k) sinh ζt)/(ζ sinh ζt + (h/k) cosh ζt) (my algebra, multiplying numerator and denominator by e^{−ζt}). That is the reciprocal of the 2003 Eq. (18).
  - The 2003 paper states this itself: "Equation (30) is merely the reciprocal of a similar expression reported in Yovanovich et al."
  - The formula in the request, φ = (ζ sinh(ζt) + h/k cosh(ζt))/(ζ cosh(ζt) + h/k sinh(ζt)), is the 2003 form. It must be used as a divisor, not a multiplier.
- **Mean temperature.** Both papers base R_s on the **mean (area-average) source temperature**. 1999 uses T̄_source − T̄_contact plane. 2003 uses T̄_s − T_f, minus R_1D.
- R_1D (2003) = t_1/(k_1 a b) + 1/(h a b). With half-lengths (1999), A = 4cd.
- The Case 1 and Case 2 tables above are ready-made regression targets for the solver.

### 4(b) Song, Lee, Au closed-form approximation

**Original papers not read:**
- S. Lee, S. Song, V. Au, K.P. Moran, "Constriction/spreading resistance model for electronics packaging", ASME/JSME Thermal Engineering Conference, Vol. 4, 1995 (not open access).
- S. Lee, "Calculating spreading resistance in heat sinks", Electronics Cooling, January 1998, at https://www.electronics-cooling.com/1998/01/calculating-spreading-resistance-in-heat-sinks/. Not read: the site refused every fetch with an SSL WRONG_VERSION_NUMBER error. That article's rectangle-to-circle equivalence, its Bi definition, and its worked numerical example are therefore **NOT FOUND**.

**Secondary source used:** M.M. Yovanovich, J.R. Culham, P. Teertstra, "Analytical Modeling of Spreading Resistance in Flux Tubes, Half Spaces, and Compound Disks", IEEE Trans. Components, Packaging, and Manufacturing Technology Part A, 21(1), March 1998, 168–176. It cites "[25] S. Song, S. Lee, and V. Au" and "[26] S. Lee, S. Song, V. Au, and K. P. Moran".
**URL:** https://uwaterloo.ca/microelectronics-heat-transfer-laboratory/sites/default/files/uploads/documents/spreading_resistance_1-mhtl98-2.pdf
**Date read:** 2026-12-13

**Quotes** (equations are images in the PDF; transcribed from rendered pages 5–6):
> "C. Correlation Equations for μ = 0 and 0 < Bi < ∞"
> "Song et al. [25] and Lee et al. [26] developed simple closed-form expressions for the dimensionless constriction resistance based on the area-average and centroid temperatures. They defined the dimensionless constriction parameter as ψ = √π k a R_c and gave the following expressions for the area-average temperature:
> ψ_ave = ½(1 − ε)^{3/2} φ_c   (27)
> and for the centroid temperature
> ψ_max = (1/√π)(1 − ε) φ_c   (28)
> with
> φ_c = (Bi tanh(δ_c τ) + δ_c) / (Bi + δ_c tanh(δ_c τ))   (29)
> and
> δ_c = π + 1/(√π ε).   (30)"
(equation transcribed)

> "Song et al. [25] and Lee et al. [26] reported that the above approximations are within ±10% of the analytical results and the numerical results of [24]. They did not, however, indicate where the maximum errors occur."

> Nomenclature (rendered page 1): "a Source radius (m)." ; "b Heat spreader radius (m)." ; "Bi Biot number ≡ hb/k_1." ; "ε Relative source size ≡ a/b." ; "τ Dimensionless thickness ≡ t/b." ; "μ Heat flux distribution parameter (see Fig. 2)."

> "They nondimensionalized the constriction resistance based on the centroid and area-average temperatures using the square root of the contact area as recommended by [12]"

**Numbers given:** none (no worked example in this secondary source).

**Notes:**
- In this source, ε, τ and Bi are defined for a **circular** source of radius a on a disk of radius b.
- The rectangular-source use in Lee's Electronics Cooling article maps rectangles to equivalent radii. That mapping was not read, so it must not be assumed from here.
- The quantity the request calls "λ = π^(3/2)/√π …" appears in this source as δ_c = π + 1/(√π ε).
- μ = 0 means isoflux.
- Use ψ = √π k a R_c to convert back to R_c.

---

## 5. Two-resistor (2R) compact thermal model; definitions of θJC and θJB

**Source A:** ROHM Co., Ltd., "Two-Resistor Model for Thermal Simulation", Application Note No. 62AN156E Rev.001, April 2020.
**URL:** https://fscdn.rohm.com/en/products/databook/applinote/common/two_resistor_model_for_thermal_simulation-e.pdf
**Date read:** 2026-12-13

**Quotes:**
> "For the CTM, JEDEC Solid State Technology Association has standardized two types of thermal models." (table: "Two-resistor model … Standard JESD15-3"; "DELPHI model … JESD15-4")

> "The physical arrangement of the two-resistor model is composed of three nodes as shown in Figure 2. … Junction Node, Case Node, and Board Node represent the thermal source of the chip, the upper surface of the package, and the circuit board temperature at a position of 1 mm from the edge of the device, respectively. Two thermal resistors are connected between the junction and the case and between the junction and the board."

> "Case Node is considered to be in direct thermal contact with the environment immediately above the top part of the package (normally, air or thermal conducting material used together with the heat sink). Board Node is considered to be in direct thermal contact with the environment immediately below the footprint of the package (normally, the printed circuit board)."

> "Furthermore, no thermal flow is considered to be transferred from the side surfaces of the package to the surrounding fluid in this model."

> "The methods of thermal resistance measurement are described for θJB in JEDEC Standard JESD51-8 and for θJC in JESD51-14."

> "θJB＝(TJ − TB)/P [°C/W] (1)  TJ: Junction temperature when the device reaches the steady state after Power P is applied [°C] TB: Circuit board temperature in the steady state [°C]"

> "The temperature monitoring point is at the center of one side of the package, and within 1 mm from the periphery."

**Source B:** Autodesk CFD 2014 help, "Compact Thermal Model".
**URL:** https://help.autodesk.com/cloudhelp/2014/ENU/SimCFD/files/GUID-2DBD3B52-3D64-409C-81F3-1B9DB5617793.htm
**Date read:** 2026-12-13

**Quotes** (via the fetch tool):
> "The typical two resistor compact thermal model consists of just three nodes: the junction, the case, and the board."
> "The sides of a two resistor compact model are considered adiabatic."
> "Only the case and board sides allow heat transfer to their surroundings."
> "the literature indicates that they are typically accurate to about 10-30%."
> "Unlike a detailed component model, the two resistor compact model is modeled as a simple cuboid."

**Source C:** D. Edwards, H. Nguyen, Texas Instruments, "Semiconductor and IC Package Thermal Metrics", SPRA953D (December 2003, revised March 2024).
**URL:** https://www.ti.com/lit/an/spra953d/spra953d.pdf
**Date read:** 2026-12-13

**Quotes:**
> "EIA/JESD51-1 states that RθJC is, "the thermal resistance from the operating portion of a semiconductor device to outside surface of the package (case) closest to the chip mounting area when that same surface is properly heat sunk so as to minimize temperature variation across that surface.""

> "The top surface is the surface of the package facing away from the PCB, whereas the bottom surface is the surface of the package facing toward the PCB."

> "The junction-to-board thermal resistance, or junction-to-pin thermal resistance, attempts to represent the thermal resistance between the package and the board with one number. … Furthermore, the concept of RθJB implies that the board temperature under the device is uniform temperature (single node), which is erroneous. Nevertheless, a single thermal metric like Rθ(JB) is useful for a first-pass estimation of junction temperature based on the following simple three-resistor thermal approximation as shown in Figure 4-1. In this model, the resistance from the junction-to-board is simply the Rθ(JB) value. The resistance between the junction and case surface is simply the RθJC value. The ambient resistance, Rθ(a), is calculated from the convective heat loss and radiation loss from the top of the package."

> "When steady state is achieved, the delta between the junction and pin temperatures is divided by the total power dissipated. This procedure is defined more precisely in JESD 51-8."

> "For plastic packages, ΨJT is typically 0.5°C/W–2°C/W compared to RθJC values of 4°C/W–15°C/W."

**Notes:**
- Model: junction node → θJC(top) → case/top face, and junction node → θJB → board/bottom footprint. The sides are adiabatic, per ROHM and Autodesk.
- θJC here means junction to the **top** case. ROHM labels it θJCtop. TI distinguishes RθJC(top) from RθJC(bot).
- ROHM states that θJB is referenced to the board 1 mm from the package edge.
- The JEDEC standards themselves were not opened.

---

## 6. Natural convection correlations

**Source A:** Y. Shabany, "Natural Convection Heat Transfer", ME 211 Advanced Heat Transfer slides, San José State University.
**URL:** https://www.sjsu.edu/people/younes.shabany/courses/NaturalConvectionHeatTransfer.pdf
**Date read:** 2026-12-13

**Quotes** (slides 136–138, transcribed from rendered pages):
> "For a vertical plate with length L the characteristic length δ=L."
> "The natural convection flow is laminar if Ra_L<10⁹ and is turbulent if Ra_L>10⁹."
> "Average Nusselt number correlations for an isothermal vertical plate are
> Nu̅_L = 0.59 Ra_L^{1/4}   10⁴ < Ra_L < 10⁹
> Nu̅_L = 0.1 Ra_L^{1/3}   10⁹ < Ra_L < 10¹³
> where Nu̅_L = h̅L/k and Ra_L = Gr_L Pr = gβ(T_s − T_∞)L³/(να)"
> "The following correlation may be used for the entire range of Ra_L
> Nu̅_L = {0.825 + 0.387 Ra_L^{1/6} / [1 + (0.492/Pr)^{9/16}]^{8/27}}²"
> "Nusselt Number Correlations above Hot Horizontal Plates … For a horizontal plate the characteristic length is δ=A_s/P where A_s and P are surface area and perimeter of the plate. Average Nusselt number correlations are
> Nu̅_δ = 0.54 Ra_δ^{1/4}   10⁴ ≤ Ra_δ ≤ 10⁷
> Nu̅_δ = 0.15 Ra_δ^{1/3}   10⁷ ≤ Ra_δ ≤ 10¹¹"
> "Nusselt Number Correlations under Hot Horizontal Plates … The characteristic length is δ=A_s/P where A_s and P are surface area and perimeter of the plate. Average Nusselt number correlations are
> Nu̅_δ = 0.27 Ra_δ^{1/4}   10⁵ ≤ Ra_δ ≤ 10¹¹"
(equation transcribed)

**Source B:** M. Bahrami, "Natural Convection", ENSC 388 (F09) course notes, Simon Fraser University.
**URL:** https://www.sfu.ca/~mbahrami/ENSC%20388/Notes/Natural%20Convection.pdf
**Date read:** 2026-12-13

**Quotes:**
> "Note that for ideal gases, β=1 / T∞"
> "Isothermal Horizontal Plate The characteristics length is A/p where the surface area is A, and perimeter is p. a) Upper surface of a hot plate … b) Lower surface of a hot plate"
> Worked example: "We first determine the film temperature as Tf = (Ts + T∞) / 2 = 35°C = 308 K The properties are: β = 1 / 308 = 3.25x10‐3, k = 0.02685 (W/mK), ν = 16.5x10‐6, Pr = 0.7"
> "Example 1: isothermal vertical plate A large vertical plate 4 m high is maintained at 60°C and exposed to atmospheric air at 10°C. Calculate the heat transfer if the plate is 10 m wide."

**Source C (full-range Churchill–Chu restated, with range):** A.G. Jaffer, "Natural Convection Heat Transfer From an Isothermal Plate", arXiv:2201.02612v6 (21 Jan 2023).
**URL:** https://arxiv.org/pdf/2201.02612
**Date read:** 2026-12-13

**Quote** (equation transcribed from the text layer):
> "The natural convection heat transfer formula developed by Churchill and Chu [5] for a vertical rectangular isothermal plate of height L is: Nu^{1/2} = 0.825 + 0.387 Ra^{1/6} / [1 + (0.492/Pr)^{9/16}]^{8/27}   1 ≤ Ra ≤ 10¹²   (2)"

**Laminar form, Nu = 0.68 + 0.670 Ra^{1/4}/[1 + (0.492/Pr)^{9/16}]^{4/9}:** **NOT FOUND verbatim.**
- The SNU OCW notes (ocw.snu.ac.kr) failed with a DNS error.
- The University of Michigan Deep Blue copy returned HTTP 403.
- No other readable source was found.

**Notes:**
- Ra = gβ(T_s − T_∞)L³/(να), from Source A.
- Bahrami's notes say β = 1/T∞ in the text, but his worked example uses β = 1/T_film. The app should use 1/T_film (K) and evaluate properties at T_film, as the example does.
- Lower-surface range: 10⁵ ≤ Ra ≤ 10¹¹ per Shabany. The 0.52 Ra^{1/5} variant was **NOT FOUND**.

---

## 7. Forced convection over a flat plate in parallel flow

**Source:** Ansys Innovation Space, "Forced Convection Over a Flat Plate", Forced Convection in External Flows – Lesson 3 (handout, December 2019).
**URL:** https://innovationspace.ansys.com/courses/wp-content/uploads/sites/5/2021/02/LT4_C2_L3-Handout-v2.pdf
**Date read:** 2026-12-13

**Quotes** (from the PDF text layer):
> "For 𝑃𝑟≥0.6, the average heat transfer coefficient for laminar flow is: h̄_x = (1/x)∫₀ˣ h_x dx = 0.332 Pr^{1/3} (k/x)(V∞/ν)^{1/2} ∫₀ˣ dx/√x = 2h_x"
> "The corresponding average Nusselt number for laminar flow over a flat plate is: Nu̅_x = h̄_x x/k = 0.644 Re_x^{1/2} Pr^{1/3} = 2Nu_x" [sic, see notes]
> "For Laminar Flow over a Flat Plate, the Average Nusselt Number is twice the Local Nusselt Number."
> "Laminar Flow Regime < 3.5 × 10⁵ - 10⁶ … Transitional Flow Regime* 3.5 × 10⁵ −10⁶ < 𝑅𝑒𝑥< ~3 × 10⁶ … Turbulent Flow Regime 𝑅𝑒𝑥> ~3 × 10⁶"
> "𝑁𝑢𝑥= 0.0296𝑅𝑒𝑥^{4/5}𝑃𝑟^{1/3}  0.6 ≲𝑃𝑟≲60"
> "Mixed Boundary Layer Conditions … Nu̅_x = (0.037 Re_L^{4/5} − A) Pr^{1/3}, A = 0.037 Re_{x,c}^{4/5} − 0.664 Re_{x,c}^{1/2}, 0.6 ≲ Pr ≲ 60, Re_{x,c} ≲ Re_L ≲ 10⁸ where, A is a constant estimated from the critical Reynolds Number, Re_{x,c}"
(equation transcribed)

**Numbers given:**
- Constants 0.332, 0.664 (in A), 0.0296, 0.037.
- Ranges: 0.6 ≲ Pr ≲ 60, Re_{x,c} ≲ Re_L ≲ 10⁸.
- Laminar below 3.5×10⁵–10⁶.

**Notes:**
- The handout's laminar line prints **0.644**, which conflicts with its own derivation (2 × 0.332 = 0.664) and with the 0.664 in its A formula. Use 0.664 and treat 0.644 as a typo.
- The handout does not print "871" or "Re_crit = 5×10⁵". With Re_{x,c} = 5×10⁵, A = 0.037·(5×10⁵)^0.8 − 0.664·(5×10⁵)^0.5 ≈ 1340.8 − 469.5 = **871.3** (my calculation).
- Exact verbatim "(0.037 Re^{4/5} − 871) Pr^{1/3}" with Re_crit = 5×10⁵: **NOT FOUND**. The Huddersfield accepted manuscript (eprints.hud.ac.uk/33307) returned a bot-protection page. The White Rose copy timed out.

---

## 8. Dry air properties at 1 atm

**Source:** The Engineering ToolBox (2005), "Dry Air Properties" (Dry Air Thermodynamic and Physical Properties – Density, Specific Heat, Viscosity).
**URL:** https://www.engineeringtoolbox.com/dry-air-properties-d_973.html
**Date read:** 2026-12-13

**Quotes:**
- Header cells, as returned by the fetch tool: "Temperature (K)", "Specific Heat (cp)" with sub-headers "cp (kJ/kgK)" and "cv (kJ/kgK)", "Ratio of Specific Heats (k) (cp/cv)", "Dynamic Viscosity (μ) (10-5 kg/m s)", "Thermal Conductivity (10-5 kW/m K)", "Prandtl Number", "Kinematic Viscosity (ν) (10-5 m2/s)", "Density (ρ) (kg/m3)", "Thermal Diffusivity (α) (10-6 m2/s)".
- Footnote: "At pressure 1 atm."

**Numbers given (rows copied as returned):**

| T (K) | cp (kJ/kgK) | cv (kJ/kgK) | k = cp/cv | μ (10⁻⁵ kg/m s) | Thermal cond. (10⁻⁵ kW/m K) | Pr | ν (10⁻⁵ m²/s) | ρ (kg/m³) | α (10⁻⁶ m²/s) |
|---|---|---|---|---|---|---|---|---|---|
| 250 | 1.0031 | 0.7160 | 1.401 | 1.599 | 2.227 | 0.720 | 1.132 | 1.412 | 15.72 |
| 300 | 1.0049 | 0.7178 | 1.400 | 1.846 | 2.624 | 0.707 | 1.568 | 1.177 | 22.18 |
| 350 | 1.0082 | 0.7211 | 1.398 | 2.075 | 3.003 | 0.697 | 2.056 | 1.009 | 29.50 |
| 400 | 1.0135 | 0.7264 | 1.395 | 2.286 | 3.365 | 0.688 | 2.591 | 0.8824 | 37.66 |

**Cross-check source:** Engineering ToolBox, "Air – Thermal Conductivity vs. Temperature" (https://www.engineeringtoolbox.com/air-properties-viscosity-conductivity-heat-capacity-d_1509.html), read 2026-12-13. Values at 1 atm, in mW/m K:
- −25 °C: 22.41
- 25 °C: 26.24
- 80 °C: 30.23
- 125 °C: 33.33

**Notes:**
- Unit traps: conductivity is in 10⁻⁵ kW/m K, so 2.624 means 0.02624 W/m K. Viscosity and ν are ×10⁻⁵, and α is ×10⁻⁶.
- The table was returned through the fetch tool (an HTML table), not as a direct text copy.
- Not a university or NIST source. A NIST or Incropera A.4 reproduction was not obtained in this session.

---

## 9. Stefan–Boltzmann constant

**Source:** NIST, The NIST Reference on Constants, Units, and Uncertainty, "Stefan-Boltzmann constant" (CODATA 2022).
**URL:** https://physics.nist.gov/cgi-bin/cuu/Value?sigma
**Date read:** 2026-12-13

**Quotes** (via the fetch tool):
> "Stefan-Boltzmann constant"
> "5.670 374 419... x 10-8 W m-2 K-4"
> "Standard uncertainty (exact)"
> "Source: 2022 CODATA"

**Notes:** σ = 5.670374419×10⁻⁸ W m⁻² K⁻⁴. It is exact because it derives from the exact SI constants.

---

## 10. de Vahl Davis (1983) differentially heated square cavity benchmark

**Source A (full table incl. Ra = 10³ and velocities):** Y. Han, X. Xie, "Robust globally divergence-free weak Galerkin finite element methods for natural convection problems", arXiv:1903.09506. Table 3 column "Ref. [12]" is de Vahl Davis; the text says "compared with the famous benchmark solutions of de Vahl Davis [12]".
**URL:** https://arxiv.org/pdf/1903.09506
**Date read:** 2026-12-13

**Quotes:**
> "This problem describes the two-dimensional flow of a Boussinesq fluid in an upright square cavity of side L=1. Fig.2 shows the physical domain with the boundary conditions. The velocity is zero on all the boundaries. The horizontal walls are insulated with ∂T/∂n=0, and the vertical sides are at temperatures T_H=1 and T_C=0. We take Ω=Ω_f=[0,1]×[0,1], κ=1, Pr=0.71, f=0, and g=0."

> "u1max the maximum horizontal velocity on the vertical mid-plane of the cavity; u2max the maximum vertical velocity on the horizontal mid-plane of the cavity; Nu the average Nusselt number throughout the cavity; Numax the maximum value of the local Nusselt number on the boundary at x=0; Numin the minimum value of the local Nusselt number on the boundary at x=0"

**Numbers given:** Table 3 ("Natural convection in a square cavity: comparison with the benchmark solutions"), column Ref. [12] = de Vahl Davis, transcribed from the rendered page:

| Ra | u1_max | u2_max | Nu̅ | Nu_max | Nu_min |
|---|---|---|---|---|---|
| 10³ | 3.649 | 3.697 | 1.118 | 1.505 | 0.692 |
| 10⁴ | 16.178 | 19.617 | 2.243 | 3.528 | 0.586 |
| 10⁵ | 34.81 | 68.22 | 4.519 | 7.717 | 0.729 |
| 10⁶ | 64.63 | 219.36 | 8.800 | 17.925 | 0.989 |

The Ra = 10⁷ entries in that column are starred: "The benchmark solutions with * were mentioned in [23] when Ra=10⁷". They are not de Vahl Davis 1983.

**Source B (problem statement, gravity direction, independent copy of Nu̅):** T. Gjesdal, C.E. Wasberg, Ø. Andreassen, "Spectral element simulations of buoyancy-driven flow", arXiv:physics/0305049 (MekIT'03, 2003).
**URL:** https://arxiv.org/pdf/physics/0305049
**Date read:** 2026-12-13

**Quotes:**
> "The results of de Vahl Davis were produced, for Rayleigh numbers in the range 10³–10⁶, using a stream-function/vorticity formulation discretised by a second-order finite difference method on a regular mesh."
> "The problem comprises a square box of side length Lx = Ly = L filled with a Boussinesq fluid characterized by a Prandtl number, Pr = 0.71. The vertical walls are kept at a constant temperature, Thot and Tcold, respectively while the horizontal lid and bottom are insulated with zero heat flux. The direction of gravity is downwards, i.e. in the negative y-direction."
> Table 1: "de Vahl Davis : 2.243 4.519 8.800" (Ra = 10⁴, 10⁵, 10⁶); "Hortmann et al.: 2.245 4.522 8.825".

**Notes:**
- The velocities are dimensionless. Source A uses κ = 1, consistent with scaling by α/L; check this scaling before comparing.
- Source A takes Nu_max and Nu_min on the hot wall x = 0.
- Hortmann et al. (1990) give more accurate values: 2.245, 4.522, 8.825. The de Vahl Davis values are second-order finite-difference results; allow about 1 % tolerance.
- Source A does not state which wall is hot in the quoted sentence. Its Nu_max/min are "on the boundary at x=0", consistent with T_H on the left. Source B does not say left or right.

---

## 11. Typical material properties

| Material | Value | Source (URL, read 2026-12-13) | Verbatim |
|---|---|---|---|
| Copper (pure) | 401 W/m K at 0 °C; 392 at 127 °C | Engineering ToolBox, "Metals – Thermal Conductivities", https://www.engineeringtoolbox.com/thermal-conductivity-metals-d_858.html | rows "Copper 0 401", "Copper 127 392" (columns "Temperature - t - (oC)", "Thermal Conductivity - k - (W/m K)"); also "Copper, electrolytic (ETP)" 0–25 °C, 390 W/m K (via fetch tool) |
| Copper (in app notes) | 4 W/(cm K) = 400 W/m K | TI SNVA419C (Section 2) | "λCu = 4 W / cm K" |
| FR-4 through-plane | 0.0023 W/(cm °C) = 0.23 W/m K | TI SNVA419C, Table 1 | "thermal conductivity of FR-4 (λFR4) = 0.0023 W / (cm °C)" |
| FR-4 (model input) | 0.4 W/mK | Culham et al. (Section 1), Table 1 | "FR4 0.5263 0.4" |
| PCB substrate (tool default) | 0.2 W/m-K | Ansys Icepak help (Section 1) | "Ansys Icepak always uses a value of 0.2 W/m-K for this macro" |
| FR-4 in-plane (glass-epoxy alone) | **NOT FOUND** | — | — |
| Aluminium 6063-T5 | NIST cryogenic fit, valid 4–295 K | NIST TRC, "Material Properties: 6063-T5 Aluminum (UNS A96063)", https://trc.nist.gov/cryogenics/materials/6063_T5%20Alulminum/6063-T5Aluminum_rev.htm | "log10 y = a+b(log10 T) + … + i(log10 T)8"; a = 22.401433, b = −141.13433, c = 394.95461, d = −601.15377, e = 547.83202, f = −305.99691, g = 102.38656, h = −18.810237, i = 1.4576882; units "W/(m-K)"; data range "4-296"; equation range "4-295"; curve-fit error "2" (%) (via fetch tool) |
| Epoxy mold compound | 0.9 W/m-K (model input) | TI SPRA953D (Section 5) | "Mold compound thermal conductivity: 0.9 W/m-K" |
| Silicon | 1.3 W/(cm °C) = 130 W/m K | Ioffe Institute NSM archive, "Si – Silicon, thermal properties", https://www.ioffe.ru/SVA/NSM/Semicond/Si/thermal.html | "Thermal conductivity: 1.3 W cm-1°C-1"; also "Specific heat: 0.7 J g-1°C-1", "Thermal diffusivity: 0.8 cm2/s" (no temperature stated on the page) |
| Silicon vs T | 168 W/m K at 0 °C; 98.9 at 127 °C | Engineering ToolBox metals page (above) | rows "Silicon 0 168", "Silicon 127 98.9" |
| TIM (phase-change, Infineon TIM2.0) | 5.2 W/m·K | Infineon, "Pre-Applied phase change Thermal Interface Material 2.0", Application note AN-2025-03, Rev. 1.1 (2026-06-01), https://www.infineon.com/assets/row/public/documents/60/42/infineon-an-2025-03-pre-applied-phase-change-thermal-interface-material-applicationnotes-en.pdf | Table 1 "Properties of TIM2.0": "Thermal conductivity 5.2 W/m∙K"; "Phase-change temperature > 45 °C"; "Continuous operating temperature limit 150 °C"; also "TIM contributes up to 60% of the total thermal resistance." |
| TIM area resistance (K cm²/W) | **NOT FOUND** | — | — |

**Notes:**
- Evaluating the NIST 6063-T5 fit gives about 214 W/m K at 100 K, about 199 at 200 K and about **201 W/m K at 295 K** (my calculation). Do not extrapolate the fit above 295 K.
- Distributor sheets list about 209 W/m K for 6063-T5, but these were not read here.
- The "148 W/m K" silicon value was **NOT FOUND** in a source read here. Silicon k falls steeply with temperature (Engineering ToolBox rows), so the app should take k(T) for silicon.
- The epoxy mold compound value of 0.9 W/m-K is a model input in TI's study, not a measured datasheet value.

---

## 12. Published PCB / electronics-cooling benchmarks with numbers

**12(a) JEDEC high-k test board, from an open TI document.** Source: TI SPRA953D (Section 5), URL https://www.ti.com/lit/an/spra953d/spra953d.pdf, read 2026-12-13.

Quotes, from the list of inputs for TI's modelled RθJA study:
> "Size: 114.3 mm × 76.2 mm × 1.6 mm"
> "Thermal vias: 9 × 9 connecting die pad to ground plane (only for 2s2p PCB with exposed pad)"
> "Type: JEDEC high-k (2s2p) and low-k (1s0p) as defined in JESD 51-7 and JESD 51-3, respectively"
> "Size, type, pin: 14 mm × 14 mm × 1.1 mm, TQFP, 128" ; "Die size: 8.4 mm × 8.3 mm" ; "Die thickness: 0.31 mm for exposed pad; 0.28 mm for non-exposed" ; "Die pad size: 10.5 mm × 9.2 mm × 0.15 mm" ; "Die attach impedance: 5.77°C-mm2/W" ; "Mold compound thermal conductivity: 0.9 W/m-K" ; "Ambient temperature: 25°C" ; "Power dissipation: 1 W"
> "A 2s2p (double signal layer, double buried power plane) configuration gives a best case performance estimate assuming a sparsely populated, high-trace-density board design with buried power and ground planes."

Note: the copper thicknesses and plane coverage of the JESD51-7 board are not given in this document. **NOT FOUND** without the paywalled standard.

**12(b) Conjugate PCB coupon (analytical Fourier-series model).** Source: Culham, Teertstra, Yovanovich (Section 1), read 2026-12-13.

> "The base case used in this study consists of a 50 mm x 50 mm x 1.62 mm substrate with two signal planes and three dielectric planes as described in Table 1. A 25 mm x 25 mm heat source is concentrically located on the top surface, with 2.5 W of heat input directed into the substrate. A uniform convective boundary condition of 5 W / m2K is imposed on the upper and lower exposed surfaces (not on the heat source). Since the coupon is designed to represent an isolated section of a larger PCB, the side walls of the coupon are treated as adiabatic, representing a plane of symmetry within the PCB."

Layer stack and bulk conductivities: see Section 1, Tables 1–2. The figures with the resulting effective conductivities were not transcribed.

**12(c) Plate/heat-sink spreading cases with temperatures.** See Section 4(a): Muzychka et al. (2003) Cases 1(a), 1(b), 2 and 3, with full input data and resulting temperatures (Tables 1, 2 and 4, plus 80.61 °C and 78.87 °C).

**12(d) Natural convection benchmark.** See Section 10.

**Notes:**
- 12(b) and 12(c) are analytical (series-solution) references, not experiments. They are ideal for verifying the conduction solver with an h boundary condition.
- A published **experimental** heated-plate data set with numbers was **NOT FOUND** in a readable source this session.

---

## 13. OpenFOAM v2412 (ESI): chtMultiRegionFoam / chtMultiRegionSimpleFoam set-up keywords

**Source A:** OpenFOAM v2412 API guide, turbulentTemperatureCoupledBaffleMixedFvPatchScalarField.H.
**URL:** https://api.openfoam.com/2412/turbulentTemperatureCoupledBaffleMixedFvPatchScalarField_8H_source.html
**Date read:** 2026-12-13 (page header shows v2412)

**Quotes** (via the fetch tool):
> "Mixed boundary condition for temperature, to be used for heat-transfer on back-to-back baffles. Optional thin thermal layer resistances can be specified through thicknessLayers and kappaLayers entries."
> "Specifies gradient and temperature such that the equations are the same on both sides: - refGradient = zero gradient - refValue = neighbour value - mixFraction = nbrKDelta / (nbrKDelta + myKDelta()) where KDelta is heat-transfer coefficient K * deltaCoeffs"
> "The thermal conductivity kappa can either be retrieved from various possible sources, as detailed in the class temperatureCoupledBase."
```
<patchName>
{
    type compressible::turbulentTemperatureCoupledBaffleMixed;
    Tnbr T;
    thicknessLayers (0.1 0.2 0.3 0.4);
    kappaLayers (1 2 3 4);
    kappaMethod lookup;
    kappa kappa;
    value uniform 300;
}
```

**Source B:** OpenFOAM v2412 API, class temperatureCoupledBase.
**URL:** https://api.openfoam.com/2412/classFoam_1_1temperatureCoupledBase.html
**Date read:** 2026-12-13

**Quotes** (via the fetch tool):
> "fluidThermo: use fluidThermo and default compressible::turbulenceModel to calculate kappa"
> "solidThermo: use solidThermo kappa()"
> "directionalSolidThermo: uses look up for volSymmTensorField for transformed kappa vector"
> "lookup: lookup volScalarField (or volSymmTensorField) with name defined by 'kappa'"
> "function: kappa, alpha directly specified as Function1"

**Source C:** OpenFOAM v2412 API, regionProperties.C.
**URL:** https://api.openfoam.com/2412/regionProperties_8C_source.html
**Date read:** 2026-12-13

The dictionary is "regionProperties" in "runTime.time().constant()", and "iodict.readEntry("regions", props);". From regionProperties.H (https://api.openfoam.com/2412/regionProperties_8H_source.html):
> "Gives per physics ('fluid', 'solid') the names of the regions."

**Source D:** OpenFOAM v2412 API, equations of state.
- Boussinesq class: https://api.openfoam.com/2412/classFoam_1_1Boussinesq.html
  > "Incompressible gas equation of state using the Boussinesq approximation for the density as a function of temperature only: rho = rho0*(1 - beta*(T - T0))"
- Boussinesq.C: https://api.openfoam.com/2412/Boussinesq_8C_source.html
  > "rho0_(dict.subDict("equationOfState").get<scalar>("rho0")), T0_(dict.subDict("equationOfState").get<scalar>("T0")), beta_(dict.subDict("equationOfState").get<scalar>("beta"))"
- incompressiblePerfectGas.C: https://api.openfoam.com/2412/incompressiblePerfectGas_8C_source.html
  > "pRef_(dict.subDict("equationOfState").get<scalar>("pRef"))"
- incompressiblePerfectGas class: https://api.openfoam.com/2412/classFoam_1_1incompressiblePerfectGas.html
  > "Incompressible gas equation of state using a constant reference pressure in the perfect gas equation of state"
- heRhoThermo class: https://api.openfoam.com/2412/classFoam_1_1heRhoThermo.html
  > "Energy for a mixture based on density."

All read 2026-12-13.

**Source E (solid thermophysicalProperties example):** OpenFOAM v2212 release notes, "New and updated solvers and physics".
**URL:** https://www.openfoam.com/news/main-news/openfoam-v2212/solvers-and-physics
**Date read:** 2026-12-13

> "A typical constant/<region>/thermophysicalProperties for a solid region might contain"
```
thermoType
{
    type            heSolidThermo;
    mixture         pureZoneMixture;
    transport       constIso;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}
```

**Source F:** OpenFOAM documentation, chtMultiRegionFoam (2306 docs).
**URL:** https://doc.openfoam.com/2306/tools/processing/solvers/rtm/heat-transfer/chtMultiRegionFoam/
**Date read:** 2026-12-13

Quotes (via the fetch tool):
- Fluid region, mandatory: "p: pressure [pa]", "p_rgh: pressure - hydrostatic contribution [pa]", "U: velocity [m/s]", "T: temperature [K]".
- Solid region, mandatory: "T: temperature [K]".
- Tutorials: "$FOAM_TUTORIALS/heatTransfer/chtMultiRegionFoam".

**Notes:**
- **Tutorial files NOT read.**
  - develop.openfoam.com redirects to a sign-in page saying "The OpenFOAM repositories have moved to gitlab.com!".
  - The guessed gitlab.com raw paths returned 404.
  - The GitHub CLI was not authenticated.
- So these are **NOT FOUND verbatim**: a fluid-region thermophysicalProperties with `type heRhoThermo;` plus `equationOfState Boussinesq;` or `incompressiblePerfectGas;`, and a literal `regions ( fluid (...) solid (...) );` file.
- The keyword names above come from official v2412 class and source pages:
  - type names: heRhoThermo, heSolidThermo, Boussinesq, incompressiblePerfectGas, rhoConst
  - sub-dictionary "equationOfState" with rho0/T0/beta or pRef
  - "regions" in constant/regionProperties
- The pureZoneMixture example is v2212+. The classic tutorial solid uses `mixture pureMixture;` (not verified here).

---


**Source C (added 2026-12-14):** OpenFOAM v2412 source, temperatureCoupledBase.H (the kappaMethod options of the
coupled temperature condition).
**URL:** https://gitlab.com/openfoam/core/openfoam/-/raw/OpenFOAM-v2412/src/thermoTools/derivedFvPatchFields/temperatureCoupledBase/temperatureCoupledBase.H
**Date read:** 2026-12-14

**Quotes** (via the fetch tool):
> "- 'directionalSolidThermo': uses look up for volSymmTensorField for transformed kappa vector. Field name definable in 'alphaAni', named 'Anialpha' in solid solver by default"
> "alphaAni    | Name of non-isotropic alpha          | partly |"
```
nonIsotropicWall
{
    ...
    kappaMethod     directionalSolidThermo;
    alphaAni        Anialpha;
    ...
}
```
**What the app takes (cht.py study_foam):** the orthotropic board's coupled faces get `alphaAni Anialpha;` (without
it chtMultiRegionSimpleFoam stopped: "Did not find entry 'alphaAni' required for 'kappaMethod'
directionalSolidThermo", bench E8 2026-12-14).

## 14. Elmer (CSC): natural convection with Boussinesq

**Source:** P. Råback, M. Malinen, J. Ruokolainen, A. Pursula, T. Zwinger (Eds.), "Elmer Models Manual", CSC – IT Center for Science, January 20, 2026 (manual for Elmer 26.1), Chapter 2, "Navier-Stokes Equations".
**URL:** https://www.nic.funet.fi/pub/sci/physics/elmer/doc/ElmerModelsManual.pdf
**Date read:** 2026-12-13

**Quotes:**
> "For thermal incompressible fluid flows we assume that the Boussinesq approximation is valid. This means that the density of the fluid is constant except in the body force term where the density depends linearly on temperature through the equation ρ = ρ0(1 −β(T −T0)), (2.12) where β is the volume expansion coefficient and the subscript 0 refers to a reference state."

> "Constants  Gravity  Size 4 Real [x y z abs]  The above statement gives a real vector whose length is four. In this case the first three components give the direction vector of the gravity and the fourth component gives its intensity."

> Equation section (Navier-Stokes chapter): "Convection  String [None, Computed, Constant]  The convection type to be used in the heat equation, one of: None, Computed, Constant. The second choice is used for thermal flows."

> Body Force section: "Boussinesq  Logical  If set true, sets the Boussinesq model on."

> Material section: "Reference Temperature  Real  This is the reference temperature for the Boussinesq model of temperature dependence of density."
> "Heat Expansion Coefficient  real  For the Boussinesq model the heat expansion coefficient must be given with this keyword. Default is 0.0."

> Heat Equation chapter, Equation section: "Heat Equation  Logical  If set to True, solve the heat equation." / "Convection  String  The type of convection to be used in the heat equation, one of: None, Computed, Constant."

**Notes:**
- In the sif file:
  - `Boussinesq = True` goes in the **Body Force** section.
  - `Heat Expansion Coefficient` and `Reference Temperature` go in **Material**.
  - `Gravity(4) = 0 -1 0 9.82` (direction plus magnitude) goes in **Constants**.
  - `Convection = Computed` goes in the **Equation** section. It makes the heat equation use the velocity computed by the flow solver.
- "Heat Expansion Coefficient" defaults to 0.0, so buoyancy is silently off if it is omitted.
- The exact sif syntax `Gravity(4) = 0 -1 0 9.82` is the usual form but was not quoted from this manual. Only the "Size 4 Real [x y z abs]" spec was quoted.
- The licence is CC BY-ND 3.0 (manual).

---

## 15. Conjugate grid: cells through the board and the packages (own measurement, 2026-12-14)

No outside source: a numerical study of the app's own two discretisations, kept here because it sets
`cht.CONJ_Z_CELLS`.

**What failed:** bench E8 (1 W block package 10 x 10 x 1.5 mm, k 0.9, on a 40 x 30 x 1.6 mm board with the default
stack, k 20.9 in plane / 0.44 through, in a closed box of air) on the old conjugate grid (2 cells through the board,
2 through the package, 15,500 cells). Both solvers converged: OpenFOAM's temperatures moved < 1e-6 K over its last
1000 iterations, and Elmer's largest change per pseudo time step was 9e-12. Rises over the air:
OpenFOAM vs Elmer junction 80.35 / 75.02 K (+7.1 %), case 78.83 / 72.52 K (+8.7 %), board under it
62.59 / 62.23 K (+0.6 %). OpenFOAM's heat into the air was 1.0000 W.

**Why:** OpenFOAM keeps one temperature per cell, so the package's heat crosses half a board cell (0.4 mm at
0.44 W/(m K)) before it can spread in the plane. Elmer keeps one temperature per node, so the board's in-plane
conduction acts on the interface nodes themselves. With few cells through a thin, strongly anisotropic board, the
two spread the heat differently.

**Measured** (scratch script e8_fvfe.py, not shipped):
- Model: the E8 solids alone, with a film coefficient of 6 W/(m^2 K) on every exposed face.
- Discretisations: cell-centred finite volumes with harmonic-mean faces (OpenFOAM's family) vs the app's
  scikit-fem trilinear hexahedra (Elmer's family), on the same grid.
- Each row gives the FV minus FE difference in the rise at the junction / case / board, at a 2 mm in-plane cell.

| cells through board / package | junction | case | board |
|---|---|---|---|
| 2 / 2 (old grid) | +6.0 % | +7.5 % | -0.1 % |
| 2 / 8 | +4.9 % | +6.2 % | -0.1 % |
| 8 / 2 | +2.0 % | +2.8 % | +0.8 % |
| 4 / 4 | +2.0 % | +3.0 % | +0.4 % |
| 6 / 6 | +1.2 % | +2.0 % | +0.7 % |
| **8 / 8 (new minimum)** | **+0.9 %** | **+1.6 %** | **+0.8 %** |
| 16 / 16 | +0.7 % | +1.2 % | +1.0 % |
| 8 / 8, 1 mm in plane | +0.6 % | +1.0 % | +0.2 % |

- Both families converge to the same answer.
- The FE result moves less: at 2 / 2 its junction rise is 2 % low, against about 4 % high for FV.
- The board's resolution through its thickness matters most.
- At 2 / 2 the surrogate shows the same gap pattern as E8 itself.

**What the app takes:**
- `cht.study_grid` puts at least `CONJ_Z_CELLS` = 8 cells through the board and through every package.
- The E8 grid becomes 24,800 cells.
- The default 100 x 80 mm board with its finned heat sink goes from 224,250 to 291,525 cells.
- The air box keeps its cells: the grid is rectilinear, so the added planes also run through the air.

**OpenFOAM pressure solver:**
- In the same E8 run, GAMG for p_rgh stopped at its iteration limit, `No Iterations 1000`, on 2134 of 4000 steps.
- Those steps sat at a final residual of about 4e-8 against a tolerance of 1e-10.
- The cause is round-off: the absolute pressure is about 1e5 Pa and carries sub-pascal buoyancy differences.
- Those steps took 97 % of the 54-minute run.
- `cht.fluid_solution` now sets `maxIter 50` for p_rgh. The converged answer does not change, because those
  iterations reduced nothing.

**E8 re-run on the new grid (2026-12-15):**
- PASS. OpenFOAM vs Elmer: junction +1.29 %, case +2.11 %, board +1.12 %.
- OpenFOAM took 4 min (54 before), but it had not settled at its fixed 4000 iterations:
  - The hottest solid still moved 1.6e-3 of its rise per 500 iterations.
  - The thinner cells slow SIMPLE down, and chtMultiRegionSimpleFoam (ESI v2412) does not stop on `residualControl`;
    its log has no convergence message.
- **What the app takes:** `cht.study_foam` runs in chunks of 4000 iterations until the hottest solid moves less than
  1e-4 of its rise over 500 iterations (`SETTLE`). After 16000 iterations it stops with an error, so there is no
  OpenFOAM result, as with Elmer's pseudo time steps.
- E8 with it:
  - Not settled at 4000; settled to 2.5e-6 at 8000.
  - Junction 102.91 degC (102.80 at 4000).
  - Heat into the air 1.0000 W (0.9984).
  - OpenFOAM vs Elmer 1.42 / 2.25 / 1.27 %.
- The cavity routine (E7) had a "converged" flag that looked for a convergence message this solver never prints. It
  now means the cavity's energy balance is closed: hot-wall and cold-wall heat equal to 1e-3. At 6000 iterations they
  agree to 1e-5 at every Ra.

---

## 16. Default cells through the board (conduction study) and Elmer's factorisation reuse (own measurement, 2026-12-14)

No outside source for the grid study. It is a numerical study of the app's own default model.

**What was measured:**
- The default electronics study (100 x 80 mm board with the default stack, k 20.9 / 0.44; U1 two-resistor package
  under the finned heat sink; U2 6 x 5 x 1 mm block, 0.6 W; natural convection and radiation).
- Solved with scikit-fem, the three conduction solvers being the same trilinear elements on the same grid, so they
  share this error and still agree to 1e-7.
- Only the cells through the orthotropic board were varied, at a 2 mm in-plane cell.
- The table gives each rise against 16 cells through the board.

| board cells | bricks | U2 junction | U2 case | board under U2 | U1 junction | scikit-fem time |
|---|---|---|---|---|---|---|
| **2 (old default)** | 8,034 | **-5.8 %** | -5.1 % | **-7.6 %** | -0.2 % | 7 s |
| 4 | 13,716 | -1.8 % | -1.7 % | -2.6 % | -0.1 % | |
| **6 (new default)** | 19,398 | **-0.8 %** | -0.8 % | **-1.2 %** | 0.0 % | 19 s |
| 8 | 25,080 | -0.4 % | -0.4 % | -0.6 % | 0.0 % | 31 s |
| 12 | 36,444 | -0.1 % | -0.1 % | -0.2 % | 0.0 % | 71 s |

- The package's own cells in height do not matter here: 6 / 2 and 6 / 6 give the same answer to 0.04 %.
- Halving the in-plane cell (4 cells, 1 mm in plane, 0.5 mm in height) moved U2 by 0.04 K.
- A small package on the thin anisotropic board needs the cells through the board, as the conjugate grid does
  (section 15).
- **What the app takes:** `model.DEFAULTS["board_cells"]` = 6. Older saved studies keep their own value.

**Run time:**
- Per solver, as the window runs them (child processes, 7 film-coefficient iterations, busy PC):
  - 2 cells: scikit-fem 12 s, CalculiX 35 s, Elmer 22 s.
  - 6 cells: CalculiX 87 s, Elmer 140 s before the change below.
- Elmer was spending about 10 s on each of the run's three load cases, re-factorising the same matrix each time.

**Elmer: `Linear System Refactorize = False`**
- **Source:** ElmerCSC/elmerfem, fem/src/DirectSolve.F90, subroutine UMFPack_SolveSystem.
- **URL:** https://raw.githubusercontent.com/ElmerCSC/elmerfem/devel/fem/src/DirectSolve.F90
- **Date read:** 2026-12-14
- **Quotes** (via the fetch tool; the ElmerSolver Manual for Elmer 26.1 does not list this keyword):
  > `  Factorize = ListGetLogical( Solver % Values, &`
  > `     'Linear System Refactorize', stat )`
  > `  IF ( .NOT. stat ) Factorize = .TRUE.`

  The factorisation is guarded by
  > `IF ( Factorize .OR. A% UmfPack_Numeric==0 ) THEN`
- **Meaning:** with False, UMFPack keeps its first numeric factorisation, which needs the same matrix in every load
  case.
  - In `solve.lin_elmer` that holds: the conductivities and film coefficients are those of the run.
  - Only the heat sources, ambient temperatures and held temperatures change between load cases.
- **Checked:**
  - The saved 8-cell run gave bit-identical temperatures on all 31,292 nodes in all three load cases.
  - Run time fell from 32 s to 15 s.
  - With held edges and without, Elmer stays 1.9e-7 / 1.7e-7 from scikit-fem.
- **What the app takes:** the keyword, when a run has more than one load case and uses the direct solver.

---

## What was not found

| Item | Missing piece | What was tried |
|---|---|---|
| 1 | Copper-coverage rule k_layer = f·k_cu + (1−f)·k_d, quoted verbatim | Electronics Cooling 1998 article (SSL error on every fetch); Ansys Icepak and Autodesk CFD help (equations are images); Altium blog (equation image); Cadence blog (body not returned) |
| 2 | The exact area-fraction expression k_z,eff = k_cu·A_cu/A + k_b(1 − A_cu/A) | TI SNVA419C and Shen et al. (2020) give the equivalent parallel-resistance form only |
| 3 | (none: fully sourced from university notes) | NPTEL slide set read but excluded (archive hostname) |
| 4(b) | Lee's Electronics Cooling 1998 article: rectangle equivalence, Bi definition, worked example | electronics-cooling.com SSL failure; formulas taken from the Yovanovich et al. 1998 review instead |
| 6 | Laminar Churchill–Chu 0.68 + 0.670 Ra^{1/4}/[…]^{4/9}; 0.52 Ra^{1/5} lower-surface variant | SNU OCW notes (DNS failure); U. Michigan Deep Blue (HTTP 403); Jaffer arXiv gives only the full-range form |
| 7 | Literal "−871" and Re_crit = 5×10⁵ | Huddersfield eprint (bot block); White Rose eprint (timeout); the Ansys handout gives the general A(Re_x,c) form, and 871 is my calculation from it |
| 8 | University or NIST air table (Incropera A.4 reproduction) | Engineering ToolBox used instead |
| 11 | FR-4 in-plane conductivity; silicon 148 W/m K; TIM area resistance (K·cm²/W); 6063-T5 single room-temperature datasheet value | asm.matweb.com (connection refused); NIST fit used for 6063-T5; Ioffe gives 1.3 W/cm °C for Si |
| 12 | JESD51-7 copper thicknesses and plane coverage; an experimental heated-plate data set with numbers | Only TI's summary of the board size and type; the standard is paywalled; Argonne/INL Cardinal V&V pages (HTTP 403); NIST NBSIR 84-2830 is scanned images (not transcribed) |
| 13 | Verbatim v2412 tutorial files (fluid thermophysicalProperties with heRhoThermo + Boussinesq/incompressiblePerfectGas, a literal regionProperties file) | develop.openfoam.com (moved to sign-in page); gitlab.com raw paths (404); GitHub CLI not authenticated; keywords sourced from the v2412 API class and source pages instead |

---

## C8 implementation: what the app takes from each section (2026-12-13)
* Section 1 eqs. (1), (2): `closed.stack` (in-plane thickness-weighted mean, through-plane series). The copper
  coverage rule f k_Cu + (1 - f) k_dielectric is the app's own modelling assumption (not found verbatim; marked so in
  the code and README). Default FR-4 0.4 W/(m K) both directions (Culham's coupon, Table 1); copper 391 W/(m K) from
  the app's material library (Aurubis C11000, solverstudio/core/materials.py).
* Section 2: `closed.via_fraction`, `closed.via_kz` - the barrel and laminate in parallel; the area-share form is
  written by the app from the per-via model (the hole is left empty).
* Section 3: `closed.fin` (adiabatic and convective tip, efficiency; Lc = L + t/2 shown for information) -
  tests/bench_electronics_thermal.py E2.
* Section 4(a): `closed.spreading_exact` - the flux-channel series derived independently (cos expansions, the same
  phi in the denominator as Muzychka 2003) and checked against the 3-D solvers (E3); 4(b) `closed.spreading_lee`
  (psi_ave, psi_max, delta_c, phi_c as transcribed; +-10 % stated accuracy) shown for information only.
* Section 5: the two-resistor network in `model.build` (junction -> Rjc -> case node, junction -> Rjb -> board
  footprint, sides adiabatic) - E4 against the network solved exactly.
* Sections 6, 7: `closed.h_natural`, `closed.h_forced` (871 = 0.037 Re_c^0.8 - 0.664 Re_c^0.5 at Re_c = 5e5,
  computed from the quoted A); section 8 table rows 250 - 400 K in `closed.AIR` (k converted from 10^-5 kW/(m K));
  section 9 sigma in `closed.SIGMA`.
* Section 10: E7 targets 1.118 / 2.243 / 4.519 / 8.800 (hot wall = left wall x = 0, as Han & Xie take Nu).
* Section 11: defaults 6063-T5 201 W/(m K) (NIST fit at 295 K, evaluated by the app), mold compound 0.9 W/(m K)
  (TI SPRA953D model input), pad 5.2 W/(m K) (Infineon TIM2.0).
* Sections 13, 14: the OpenFOAM and Elmer keywords of modules/electronics/cht.py.
* Section 15 (own measurement, 2026-12-14): `cht.CONJ_Z_CELLS` = 8 (least cells through the board and every package
  in the conjugate grid) and p_rgh `maxIter 50`.
* Section 16 (own measurement, 2026-12-14): the default `board_cells` = 6 (was 2) and Elmer's
  `Linear System Refactorize = False` across one run's load cases.
