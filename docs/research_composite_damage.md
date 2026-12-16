# Composite damage: sourced reference data

Collected 2026-12-13 for the SolverStudio composite-damage feature.

**Rules followed.** Every number and formula below comes with a quote and the URL it was read from. There are no archive.org copies, no logins and no licensed standards.

**How each kind of quote was captured:**

- **Prose and table cells** are copied verbatim from the page or PDF text layer.
- **Typeset equations** cannot be copied character-for-character from a PDF or MathML page. Two capture methods were used:
  - The page image was rendered and read. This is marked **[read from rendered page]**.
  - The equation came through the web-fetch tool's plain-text rendering of the page's MathML. This is marked **[MathML rendered as text]**.
- **Derived values** are anything I computed rather than read. They are marked **DERIVED** and are not source values.

**Notation.** Unless a quote says otherwise: 1 = fibre direction, 2 = in-plane transverse direction, X = longitudinal strength, Y = transverse strength, S_L = in-plane shear strength, S_T = transverse shear strength, T = tension, C = compression.

---

## 1. Hashin failure initiation (plane stress, 4 modes), as implemented in Abaqus

**What it is.** These are the Abaqus "Damage initiation for fiber-reinforced composites" criteria, based on Hashin (1980) and Hashin-Rotem (1973). They are evaluated on the effective stress σ̂ = Mσ.

**Source:** Abaqus 2025 documentation, public university mirror: https://docs.software.vt.edu/abaqusv2025/English/SIMACAEMATRefMap/simamat-c-damageinitfibercomposite.htm. The abaqus-docs.mit.edu copy of this page returned HTTP 410 on 2026-12-13.

The four mode equations are **[MathML rendered as text]**:

> "The initiation criteria have the following general forms:"
>
> Fiber tension ( σ̂11 ≥ 0 ): F_ft = (σ̂11/X_T)² + α(τ̂12/S_L)²
>
> Fiber compression ( σ̂11 < 0 ): F_fc = (σ̂11/X_C)²
>
> Matrix tension ( σ̂22 ≥ 0 ): F_mt = (σ̂22/Y_T)² + (τ̂12/S_L)²
>
> Matrix compression ( σ̂22 < 0 ): F_mc = (σ̂22/(2S_T))² + [(Y_C/(2S_T))² − 1] σ̂22/Y_C + (τ̂12/S_L)²

> "X_T denotes the longitudinal tensile strength; X_C denotes the longitudinal compressive strength; Y_T denotes the transverse tensile strength; Y_C denotes the transverse compressive strength; S_L denotes the longitudinal shear strength; S_T denotes the transverse shear strength; α is a coefficient that determines the contribution of the shear stress to the fiber tensile initiation criterion"

> "σ̂11, σ̂22, τ̂12 are components of the effective stress tensor, σ̂, that is used to evaluate the initiation criteria and which is computed from: σ̂ = M σ, where σ is the true stress and M is the damage operator"

The damage operator M is diagonal, with entries 1/(1−d_f), 1/(1−d_m) and 1/(1−d_s) **[MathML rendered as text]**.

> The criteria "can be specialized to obtain the model proposed in Hashin and Rotem (1973) by setting α = 0.0 and S T = Y C / 2", and the Hashin (1980) model "by setting α = 1.0".

> "The Hashin and ply fabric damage initiation criterion must be used with elements with a plane stress formulation"

> Output HSNFTCRT / HSNFCCRT / HSNMTCRT / HSNMCCRT: "Maximum value of the fiber tensile [fiber compressive / matrix tensile / matrix compressive] initiation criterion experienced during the analysis"; "a value of 1.0 or higher indicates that the criterion has been satisfied".

**Cross-check, same formulas in an open NASA report.** NASA/TM-2003-212663, Table 1 "Hashin Criteria for Plane Stress", PDF page 7: https://ntrs.nasa.gov/api/citations/20040001363/downloads/20040001363.pdf. It lists the 1973 matrix form (σ22/Y)² + (τ12/S_L)², the 1980 compression form with (σ22/2S_T)², [(Y_C/2S_T)² − 1]σ22/Y_C and (τ12/S_L)², and the fibre-compression index FI_F = −σ11/X_C.

> "Note that in some textbooks, the transverse shear strength is often approximated as ST=0.5 YC, which implies from Eqs. 7 and 9 that the fracture plane is at α0=45° and that ηT=0. Also note that with this approximation, Hashin's 1980 two-dimensional criterion for matrix failure in compression becomes identical to his 1973 criterion." (PDF p.11)

**App use.** Per-ply initiation indices F_ft, F_fc, F_mt and F_mc, each compared against 1, on the effective stress. α defaults to 0 and S_T to Y_C/2 (the Hashin-Rotem 1973 form quoted above); both are settings of the Damage panel (α = 1: Hashin 1980).

---

## 2. Damage evolution for fibre-reinforced composites (Abaqus / Matzenmiller-Lubliner-Taylor form)

**Source:** https://docs.software.vt.edu/abaqusv2025/English/SIMACAEMATRefMap/simamat-c-damageevolfibercomposite.htm. The equations are **[MathML rendered as text]**.

**Damaged elasticity matrix:**

> C_d = (1/D) [ (1−d_f)E1, (1−d_f)(1−d_m)ν21E1, 0 ; (1−d_f)(1−d_m)ν12E2, (1−d_m)E2, 0 ; 0, 0, (1−d_s)GD ]
>
> D = 1 − (1−d_f)(1−d_m)ν12ν21

**Damage variables:**

> d_f = d_f^t if σ̂11 ≥ 0, d_f^c if σ̂11 < 0;
> d_m = d_m^t if σ̂22 ≥ 0, d_m^c if σ̂22 < 0;
> d_s = 1 − (1−d_f^t)(1−d_f^c)(1−d_m^t)(1−d_m^c)

**Equivalent displacement and equivalent stress** ("Abaqus introduces a characteristic length into the formulation"):

> Fiber tension (σ̂11 ≥ 0): δ_eq^ft = L_c √(⟨ε11⟩² + α ε12²); σ_eq^ft = (⟨σ11⟩⟨ε11⟩ + α τ12 ε12) / (δ_eq^ft / L_c)
>
> Fiber compression (σ̂11 < 0): δ_eq^fc = L_c ⟨−ε11⟩; σ_eq^fc = ⟨−σ11⟩⟨−ε11⟩ / (δ_eq^fc / L_c)
>
> Matrix tension (σ̂22 ≥ 0): δ_eq^mt = L_c √(⟨ε22⟩² + ε12²); σ_eq^mt = (⟨σ22⟩⟨ε22⟩ + τ12 ε12) / (δ_eq^mt / L_c)
>
> Matrix compression (σ̂22 < 0): δ_eq^mc = L_c √(⟨−ε22⟩² + ε12²); σ_eq^mc = (⟨−σ22⟩⟨−ε22⟩ + τ12 ε12) / (δ_eq^mc / L_c)
>
> Macaulay bracket: ⟨α⟩ = (α + |α|)/2, "defined for every α ∈ ℜ".

**Linear softening damage variable:**

> "the damage variable for a particular mode is given by the following expression": d = δ_eq^f (δ_eq − δ_eq^0) / [δ_eq (δ_eq^f − δ_eq^0)]
>
> δ_eq^0 is "the initial equivalent displacement at which the initiation criterion for that mode was met"; δ_eq^f is "the displacement at which the material is completely damaged in this failure mode."
>
> "For each failure mode you must specify the energy dissipated due to failure, G c , which corresponds to the area of the triangle OAC in Figure 3." (Figure 3 caption: "Linear damage evolution.")
>
> "where G f t c , G f c c , G m t c , and G m c c are energies dissipated during damage for fiber tension, fiber compression, matrix tension, and matrix compression failure modes, respectively."

**δ_f = 2G_c/σ_eq^0.** The Abaqus page does not print this relation. It only says that G_c is the triangle area. The relation is stated explicitly in an open paper that implements the same model: Deng, Korobenko, Yan, Bazilevs, Comput. Methods Appl. Mech. Engrg. 284 (2015) 349-372, author-hosted PDF https://yan.cee.illinois.edu/files/2021/08/IGA_SHell.pdf, PDF page 12 (journal p.360):

> "Compute the final equivalent displacement at full damage as ˆδ f i = 2Gi/ ˆS0 i or, alternatively, as ˆδ f i = ri ˆδ0 i , where ri and Gi are the damage displacement ratio and fracture energy, respectively, for each mode i."

Here Ŝ0_i is the equivalent stress at initiation.

**Characteristic length L_c:**

> "The characteristic length, L c , is based on the element geometry and formulation: it is a typical length of a line across an element for a first-order element; it is half of the same typical length for a second-order element. For membranes and shells it is a characteristic length in the reference surface", "computed as the square root of the area."

Solid elements are not covered. The page restricts this model to plane-stress elements (see section 1). For a definition of l* that also covers triangular elements, see section 10.

**Viscous regularisation:**

> d_v' = (1/η)(d − d_v), "where η is the viscosity coefficient representing the relaxation time of the viscous system"; the damaged response is σ = C_d ε with C_d using the viscous damage values; a small viscosity "usually helps improve the rate of convergence of the model in the softening regime."

**Element removal:**

> By default "the upper bound to all damage variables at a material point is" d_max = 1.0. In Abaqus/Standard "a material point is considered to fail once all failure modes reach" d_max. In Abaqus/Explicit failure occurs when "either of the damage variables associated with fiber failure modes (tensile or compressive) reaches" d_max. "an element is deleted from a mesh upon material failure."

**App use.** This is the per-ply continuum damage law:

- The four damage variables come from the linear softening law.
- δ_f = 2G_c/σ_eq^0 for each mode.
- L_c = √(element area) for shell and membrane elements.
- The damaged elasticity matrix C_d is assembled into the ABD matrix.
- Viscous regularisation η is an option.
- Deletion follows the Explicit fibre-mode rule.

---

## 3. Puck action-plane criterion (plane stress) and LaRC03

### 3a. Puck

**Source A, plane-stress formulas in text form.** A. Grasso, MSc thesis, Politecnico di Torino, 2018, "Implementation of classical and advanced failure criteria for composite layered structures in FEMAP", open repository: https://webthesis.biblio.polito.it/6883/1/tesi.pdf, PDF pp.17-20. The equations below were copied from the PDF text layer. Line breaks are flattened.

> Mode A: "√(τ21/S21)² + (1 − p⊥∥(+) YT/S21)² (σ2/YT)² + p⊥∥(+) σ2/S21 = 1 − |σ1/σ1D|   (PUCK−3) This is available if σ2 ≥ 0."

> Mode B: "1/S21 (√τ21² + (p⊥∥(−)σ2)² + p⊥∥(−)σ2) = 1 − |σ1/σ1D|   (PUCK−4) The above criterion is valid if σ2 < 0 and 0 ≤ |σ2/τ21| ≤ R⊥⊥A/|τ21c|."

> Mode C: "[(τ21/(2(1 + p⊥⊥(−)S21)))² + (σ2/YC)²] YC/(−σ2) = 1 − |σ1/σ1D|   (PUCK−5)", "valid if σ2 < 0 and 0 ≤ |τ21/σ2| ≤ |τ21c|/R⊥⊥A."

The thesis places the parenthesis in Mode C oddly. In standard Puck form the denominator is 2(1 + p⊥⊥(−))·S21. Source B, below, prints it that way.

> Fracture angle: "cos θfp = √(fw R⊥⊥A/(−σ2))  (2.6.1−5)"

> "p⊥∥(−) - it is the slope of the (σn, τn1) fracture envelope for σn≤0 at σn = 0; p⊥⊥(−) - it is the slope of the (σn, τnt) fracture envelope for σn≤0 at σn = 0"

> Coupling assumption: "p⊥⊥(−)/R⊥⊥A = p⊥∥(−)/R⊥∥A = (p/r) = const  (2.6.1−6)"

> Fibre failure (strain form): "1/ϵ1T (ϵ1 + νf12/Ef1 mσf σ2) = 1"; the compressive version adds "(10γ21)²"; "In case of glass fibre, it has been usually assumed equal to 1.3, while for carbon fibre its value is about 1.1." (this refers to mσf)

**Source B, R⊥⊥A and τ21c, plus the recommended inclination parameters.** Altair HyperWorks help, "Puck Criteria (2D)": https://help.altair.com/hwdesktop/hwx/topics/panels/result_math_composites_operators_puck_criteria_r.htm. The equations are **[MathML rendered as text]**. The table cells are verbatim.

> Mode A (σ2 > 0): √[(τ12/S)² + ((1 − P⊥||(+)·Y_T/S)·σ2/Y_T)²] + P⊥||(+)·σ2/S
>
> Mode B: (1/S)·[√(τ12² + (P⊥||(−)·σ2)²) + P⊥||(−)·σ2]
>
> Mode C: [(τ12/(2(1+P⊥⊥(−))·S))² + (σ2/Y_C)²] · Y_C/(−σ2)
>
> "Where, for all the above equations we define:" R⊥⊥A = S/(2·P⊥||(−)) · [√(1 + 2·P⊥||(−)·Y_C/S) − 1]; τ21c = S·√(1 + 2·P⊥⊥(−)); P⊥⊥(−) = P⊥||(−)·R⊥⊥A/S
>
> Fibre: F_fiber = |σ1/X|, X = X_T (σ1 ≥ 0) or X_C (σ1 < 0); "The final failure is given as:" F_index = max(F_fiber, F_matrix)

> "Being [plus] and [minus], in Puck's theory, the inclination parameters respectively on the tension and compression side." "The following values are used:"
>
> | | GFRP | CFRP | OTHERWISE |
> |---|---|---|---|
> | p⊥∥(−) | 0.25 | 0.30 | 0.2 |
> | p⊥∥(+) | 0.30 | 0.35 | 0.3 |

The row labels are images on the page, with file names puck_theory_formula_minus.png and puck_theory_formula_plus.png. The page gives no value for p⊥⊥(−). It computes p⊥⊥(−) from the coupling formula above.

**Source C, mode B/C boundary and WWFE parameters.** LibreTexts, Johnson, *Aerospace Structures*, ch. 9: https://eng.libretexts.org/Under_Construction/Aerospace_Structures_(Johnson)/09%3A_Failure_initiation_in_FRP_composites. The LaTeX is quoted as served. The page's notation is p_n1 = p⊥∥ and p_nt = p⊥⊥.

> Boundary B/C (Eq. 9.50): "\sigma_{22}=-S_{T} \quad \sigma_{21}=S_{L} \sqrt{1+2 p_{n}^{(-)}}"
>
> Eq. 9.49: "S_{T}=\frac{Y_{C}}{2\left(1+p_{n t}^{(-)}\right)}"  (this S_T plays the role of R⊥⊥A)
>
> Mode B valid for "-S_{T} \leq \sigma_{22}<0"; Mode C valid for "-Y_{C} \leq \sigma_{22} \leq-S_{T}"
>
> "The inclination parameters \(p_{n1}^{(-)}=0.25\) and \(p_{n1}^{(+)}=0.30\) with \(p_{n t}^{(-)}\) computed from eq. (9.24) were used in the WWFE."

The LibreTexts table of recommended ranges (tab9.2) did not come through in the extracted text.

**Not found.** I found no open source that gives a direct recommended value of p⊥⊥(−) for CFRP or GFRP as a stand-alone number. Every source read derives it from the coupling formula.

### 3b. LaRC03 (NASA/TM-2003-212663, Dávila and Camanho, Nov 2003)

**Source:** https://ntrs.nasa.gov/api/citations/20040001363/downloads/20040001363.pdf. "PDF p." counts PDF pages; the printed page number is about PDF page − 4. The Appendix summary table is on PDF p.27 (printed p.23) **[read from rendered page]**:

> Matrix tension σ22 ≥ 0: FI_M = (1−g)(σ22/Y_is^T) + g(σ22/Y_is^T)² + (τ12/S_is^L)²
>
> Matrix compression σ22 < 0 (σ11 < −Y^C column): FI_M = (τ_eff^mT/S^T)² + (τ_eff^mL/S_is^L)²; (σ11 ≥ −Y^C column): FI_M = (τ_eff^T/S^T)² + (τ_eff^L/S_is^L)²
>
> Fiber tension σ11 ≥ 0: FI_F = ε11/ε1^T
>
> Fiber compression σ11 < 0, σ22^m < 0: FI_F = ⟨(|τ12^m| + η^L σ22^m)/S_is^L⟩; σ22^m ≥ 0: FI_F = (1−g)(σ22^m/Y_is^T) + g(σ22^m/Y_is^T)² + (τ12^m/S_is^L)²
>
> "Required Unidirectional Material Properties: E1, E2, G12, υ12, X^T, X^C, Y^T, Y^C, S^L, G_Ic(L), G_IIc(L); Optional Properties: α0, η^L"
>
> Thin embedded ply: Y_is^T = √(8G_Ic(L)/(π t Λ22^0)), S_is^L = √(8G_IIc(L)/(π t Λ44^0)), where Λ22^0 = 2(1/E2 − ν21²/E1) and Λ44^0 = 1/G12
>
> "For a thin embedded ply, g = G_Ic(L)/G_IIc(L). Otherwise, g = 1.12² (Λ22^0/Λ44^0)(Y^T/S^L)²"
>
> τ_eff^T = ⟨−σ22 cos α (sin α − η^T cos α)⟩; τ_eff^L = ⟨cos α (|τ12| + η^L σ22 cos α)⟩
>
> S^T = Y^C cos α0 (sin α0 + cos α0/tan 2α0); η^T = −1/tan 2α0; η^L ≈ −S_is^L cos 2α0/(Y^C cos² α0); "α0 = 53° or from test data."
>
> Misalignment frame: σ11^m = cos²φ σ11 + sin²φ σ22 + 2 sinφ cosφ τ12; σ22^m = sin²φ σ11 + cos²φ σ22 − 2 sinφ cosφ τ12; τ12^m = −sinφ cosφ σ11 + sinφ cosφ σ22 + (cos²φ − sin²φ) τ12; φ = (|τ12| + (G12 − X^C)φ^C)/(G12 + σ11 − σ22); φ^C = tan⁻¹[(1 − √(1 − 4(S_is^L/X^C + η^L)(S_is^L/X^C)))/(2(S_is^L/X^C + η^L))]

In the rendered Appendix, the column heads under "Matrix compression" print "σ11 < Y^C" and "σ11 ≥ Y^C". Eq. 37 and the surrounding text show the threshold is σ11 = −Y^C, so treat those headers as a sign typo.

**Thick-ply in-situ strengths.** PDF p.17 (printed p.13), Eq. 26 **[read from rendered page]**:

> Y_is^T = 1.12 √2 Y^T; S_is^L = √2 S^L

**Prose quotes** (verbatim, from the PDF text layer):

> "Puck5 determined that when loaded in transverse compression, most unidirectional graphite/epoxy composites fail by transverse shear along a fracture plane oriented at α0=53°±2°. Therefore, the coefficient of transverse influence is in the range 0.21≤ηT≤0.36." (PDF p.10)
>
> "For a typical fracture angle of α0=53° gives ST=0.378 YC" (PDF p.11)
>
> "For E-glass/epoxy and carbon/epoxy laminates, Dvorak and Laws26 calculated the transition thickness between a thin and a thick ply to be approximately 0.7 mm, or about 5 to 6 plies." (PDF p.15)
>
> "Using the WWFE strength values of XC=900 MPa, SL=80 MPa, YC=200 MPa, an assumed fracture angle in transverse compression of 53°, and Eqs. 11 and 32, we get: ηL=0.304, ϕC=5.3°. With the approximation ϕ≅ϕC, Eq. 37 gives k=1.07." (PDF p.20; these are T300/914C values)
>
> "The failure envelope for Sun's criterion (Eq. 1) was calculated using ηL=0.336 from Eq. 11." (PDF p.22; E-glass/LY556)
>
> "The in-situ shear strength did not need to be calculated since it is given by Shuart47 as SisL = 95.1 MPa." (PDF p.22)

**WWFE material tables in the same report:**

> Table 2. Properties of E-Glass/LY556 (MPa), PDF p.22: E11 53,480; E22 17,700; G12 5,830; ν12 0.278; YT 36; YC 138; SL 61
>
> Table 3. Properties of AS4-3502 (MPa), PDF p.23: E11 127,600; E22 11,300; G12 "6,00" [sic, as printed]; ν12 0.278; XC 1045; YC 244; SisL 95.1

**App use.** Puck and LaRC03 are alternative initiation criteria to Hashin (3a, 3b). Built-in validation checks are planned for:

- S_T = 0.378 Y_C at α0 = 53°.
- η_L = 0.304 and φ_C = 5.3° for X_C = 900, S_L = 80, Y_C = 200 MPa.
- The in-situ factors 1.12√2 and √2.

---

## 4. WWFE-I lamina properties and published experimental laminate failure data

### 4a. Lamina properties as supplied by the WWFE organisers ("Pristine" column)

**Source:** NASA TM-107331, Gotsis, Chamis and Minnetyan, "Prediction of Composite Laminate Fracture: Micromechanics and Progressive Fracture", Dec 1996: https://ntrs.nasa.gov/api/citations/19970010089/downloads/19970010089.pdf. Table III is on PDF p.10 (printed p.8). The cell values below were **[read from rendered page]**; the scanned text layer is noisy.

The report explains which column is which (PDF p.5): "we modified the constituent materials provided by the organizers (tables I and II) so as to match the predicted composite unidirectional (ply) properties as shown in table III." It describes the as-provided values as "Pristine" and the calibrated values as "ICAN". Only the Pristine column is used below.

> TABLE III.—MECHANICAL PROPERTIES OF VARIOUS PLIES (Pristine column)
>
> | Property | AS4/Hercules 3501-6 epoxy | T300/DFVLR BSL914C epoxy | Geretex E-glass 21XK43/Ciba Geigy LY556/HT907/DY063 epoxy | Silenka E-glass 1200 tex/Ciba Geigy MY750/HY917/DY063 epoxy |
> |---|---|---|---|---|
> | Fiber content, vol% | 60 | 60 | 62 | 60 |
> | Longitudinal modulus, GPa | 126 | 138 | 53.48 | 45.6 |
> | Transverse modulus, GPa | 11 | 11 | 17.7 | 16.2 |
> | Inplane shear modulus, GPa | 6.6 | 5.5 | 5.83 | 5.83 |
> | Poisson' ratio, Major | 0.28 | 0.28 | 0.278 | 0.278 |
> | Poisson' ratio, Through thickness | 0.4 | 0.4 | 0.4 | 0.4 |
> | Longitudinal strength, Tensile, MPa | 1950 | 1500 | 1140 | 1280 |
> | Longitudinal strength, Compressive, MPa | 1480 | 900 | 570 | 800 |
> | Transverse strength, Tensile, MPa | 48 | 27 | 35 | 40 |
> | Transverse strength, Compressive, MPa | 200 | 200 | 114 | 145 |
> | Inplane shear strength, MPa | 79 | 80 | 72 | 73 |
> | Thermal coefficient, Longitudinal, °C⁻¹ | −0.1×10⁻⁶ | −0.1×10⁻⁶ | 8.6×10⁻⁶ | 8.6×10⁻⁶ |
> | Thermal coefficient, Transverse, °C⁻¹ | 26×10⁻⁶ | 26×10⁻⁶ | 26.4×10⁻⁶ | 26.4×10⁻⁶ |

**Cross-checks:**

- The NASA/TM-2005-213530 (LaRC04) Table 4 gives E-glass/MY750 as "1280 800 40 145 73" (MPa) and "45.6 16.2 5.83" (GPa), with "the in-plane Poisson's ratio is ν12 = 0.278 and the fracture angle for pure in-plane transverse compression is αo = 53◦". Source: https://ntrs.nasa.gov/api/citations/20050110223/downloads/20050110223.pdf, PDF pp.45-46.
- The same report's Table 3 gives "E-Glass/LY556 53.48 17.7 5.83 66.5 37.5 130.3 53" (E11, E22, G12 in GPa; SL, YT, YC in MPa; α0 in degrees). It notes that these strengths "were obtained by averaging the corresponding test data". Note that LaRC03 Table 2 uses YT 36 / YC 138 / SL 61 for the same material.
- The Deng et al. (2015) Table 2 for AS4/3501-6 is identical to the Pristine column: 126 / 11 / 6.6 GPa, 0.28, 1950 / 1480 / 48 / 200 / 79 MPa. Source: https://yan.cee.illinois.edu/files/2021/08/IGA_SHell.pdf, PDF p.13.

**Ply thickness: NOT FOUND.** No open source read states the per-ply thicknesses from the WWFE Part A paper. The only related figure is from Deng et al. (2015), PDF p.12: "The laminate total thickness is 1.1 mm, and all the plies have the same thickness", for the [0/±45/90]s AS4/3501-6 laminate. DERIVED: 1.1/8 = 0.1375 mm per ply.

### 4b. Experimental WWFE laminate failure stresses (numbers)

**Source:** Deng, Korobenko, Yan, Bazilevs (2015), https://yan.cee.illinois.edu/files/2021/08/IGA_SHell.pdf, PDF p.13 (journal p.361). The data are WWFE test cases 7 and 8 from Soden, Hinton and Kaddour [46]. Verbatim:

> "Table 1 ... [0/±45/90]s AS4/3501-6 7. Uniaxial loading: hy/hx = 1/0 8. Biaxial loading: hy/hx = 2/1"
>
> "Table 3 Comparison of failure stress under uniaxial loading. Failure stage | Failure mode/location | Failure stress (MPa) IGA | Experiment | WWFE"
> "Initial | Matrix/0◦and ±45◦plies | 214 | 400 | 15–241"
> "Final | Fiber/90◦plies | 660 | 718 | 385–728"
>
> "Table 4 Comparison of failure stress under biaxial loading."
> "Initial | Matrix/0◦and ±45◦plies | 240 | 450 | 15−256"
> "Intermediate | Matrix/90◦plies | 460 | N/A | N/A"
> "Final | Fiber/90◦plies | 790 | 808 | 320–840"

The "WWFE" column is the range predicted by the WWFE participants. The "Experiment" column is the test value.

**Not found.** I found no open source with tabulated experimental numbers for these cases:

- the (±55) E-glass/MY750 tube biaxial envelopes
- the (0/90) E-glass/MY750 cross-ply
- the ±45 shear response

Open sources show these only as plots. The Soden et al. 2002 benchmark paper itself is paywalled.

**App use.** 4a is the WWFE material library (four presets). 4b gives the validation targets for the [0/±45/90]s AS4/3501-6 laminate under SR 1:0 and 2:1: final failure 718 and 808 MPa, initial failure 400 and 450 MPa.

---

## 5. Worked CLT example with numbers

### 5a. [0/90/0] graphite/epoxy, A matrix, ply stresses and Tsai-Wu first-ply failure

**Source:** S. Dağ, METU ME 451 "File 7.1, Example on failure loads of a laminate", Maple worksheet PDF: https://users.metu.edu.tr/sdag/ME451/File_7_1.pdf, pp.1-5.

The PDF text layer renders Maple operators as letters: "d" means ":=", "K" means "−", "C" means "+", "$" means "·" and "#10" means "×10". The quotes below are exactly as extracted.

**Input:**

> "n d 3" ; "h d K 7.5 1000 K 2.5 1000 2.5 1000 7.5 1000" [ply surfaces −7.5, −2.5, 2.5, 7.5 mm, in m] ; "theta d 0 Pi 2 0" [0/90/0]
>
> "# From Table 2.1 for graphite/epoxy (unit = MPa) E1 d 181000 : E2 d 10300 : nu12 d 0.28 : G12 d 7170"
>
> "sigma1Tult d 1500 : sigma1Cult d 1500 : sigma2Tult d 40 : sigma2Cult d 246 : tau12ult d 68"

**Printed results:**

> "# Units: [A]--> MPa.m" ; "evalf A ; 1869.842182 43.45386666 0. 43.45386666 1012.517281 0. 0. 0. 107.5500000" ; "evalf B ; 0. 0. 0. ..."
>
> "Astar := 5.353 #10 -4 K2.297 #10 -5 0.000 ... 9.886 #10 -4 ... 9.298 #10 -3"
>
> "Eps := 5.3534 #10 -4 Nx K2.2975 #10 -5 Nx 0.0000"
>
> 0° ply: "s11 := 97.26393020 Nx s21 := 1.313132561 Nx t121 := 0."
>
> 90° ply: "s12 := K2.626265123 Nx s22 := 5.472139550 Nx t122 := 0."
>
> Tsai-Wu, 0° ply: "solve eq1 = 1, Nx ; ... 13.39441731, K21.20099715"
>
> Tsai-Wu, 90° ply: "solve eq2 = 1, Nx ; ... 7.276559802, K43.72815701"
>
> "Nx d 7.276559802 : epsx0 d Eps 1, 1 ; epsx0 := 0.003895421991"

**Reading the result.** First-ply failure is the 90° ply at Nx = 7.2766 MPa·m, i.e. 7.28 MN/m, because A is in MPa·m. The 0° ply would fail at 13.39 MPa·m. The material is the T300/5208 set from Kaw's Table 2.1, and 1500/1500/40/246/68 MPa are the strengths used. DERIVED: the laminate is 15 mm thick, so the average stress at FPF = 7.2766/0.015 = 485 MPa.

### 5b. Two-ply 0/90 graphite/epoxy ABD matrix

**Source:** D. Roylance, MIT 3.11 module "Laminated composite plates": https://web.mit.edu/course/3/3.11/www/modules/laminates.pdf, pp.10-11 (Example 2).

> "a two-ply 0/90 layup of graphite/epoxy composite. Here each of the two plies is given a thickness of 0.5, so the total laminate height will be unity."
>
> Input: "230e9" (E1), "6.6e9" (E2), ".25" (ν12), "4.8e9" (G12), ply thickness ".5"
>
> Printed stiffness matrix, first row: "0.1185E+12 0.1653E+10 0.2942E+04 -0.2798D+11 0.0000D+00 0.7354D+03"; A66 entry "0.4800E+10"; D-block diagonal "0.9876D+10 ... 0.9876D+10 ... 0.4000D+09"
>
> "The eﬀective modulus is Ex = Ey = 1/0.2548 × 10−10 = 39.2 GPa."

**App use.** These are unit tests for the CLT core:

- 5a: the A matrix, mid-plane strain per Nx, ply stresses per Nx, and the Tsai-Wu FPF of 7.2766 MN/m.
- 5b: A11 = 1.185e11, A12 = 1.653e9, B11 = −2.798e10 and Ex = 39.2 GPa for an unsymmetric 0/90 laminate.

---

## 6. Open-hole tension with published strengths (IM7-8552, Camanho-Maimí-Dávila 2007)

**Source:** Camanho, Maimí and Dávila, "Prediction of size effects in notched laminates using continuum damage mechanics", NASA NTRS preprint (2007): https://ntrs.nasa.gov/api/citations/20070035071/downloads/20070035071.pdf.

> "Hexcel's IM7-8552 carbon epoxy unidirectional tape with a nominal ply thickness of 0.131 mm." "α11 = −5.5 × 10−6 /◦C ... α22 = 25.8 × 10−6 /◦C" (PDF p.4)
>
> Table 1 (PDF p.39): "E1 (GPa) 171.42", "E2 (GPa) 9.08", "G12 (GPa) 5.29", "υ12 0.32"
>
> Table 2 (PDF p.40), mean values in MPa: "XT 2326.2", "XC 1200.1", "Y ud T 62.3", "YC 199.8", "Sud L 92.3"
>
> Table 4, calculated in-situ strengths (MPa) (PDF p.42): "Thin embedded ply 160.2 130.2"; "Thin outer ply 101.4 107.0" (columns YT, SL)
>
> "For a fracture angle α0 = 53◦, the shear strength in the transverse direction is calculated as ST = 75.3 MPa." (PDF p.5)
>
> "Quasi-isotropic laminates were manufactured in Hexcel IM7-8552 CFRP with a stacking sequence of [90/0/ ± 45]3s. The unnotched tensile strength of the laminate, XL T, was measured using ﬁve test specimens and the average value obtained was 845.1 MPa. The average value of the failure strain, 12900 µε" (PDF p.6)
>
> "Specimens with ﬁve diﬀerent hole diameters, d=2 mm, 4 mm, 6 mm, 8 mm, 10 mm and with a width-to-diameter ratio w/d equal to 6 were tested ... following the ASTM D-5766 standard" (PDF p.6)
>
> Table 6 (PDF p.44): "OHT11 2 12 6 | OHT10 4 24 6 | OHT3 6 36 6 | OHT6 8 48 6 | OHT9 10 60 6" (columns d (mm), w (mm), w/d)
>
> "σ∞= ¯P/(wtL)" (PDF p.7)
>
> Table 7 "Results of open-hole tensile tests." (PDF p.45): "2 555.7 15.3 2.8 | 4 480.6 21.4 4.5 | 6 438.7 25.3 5.8 | 8 375.7 15.1 4.0 | 10 373.7 14.1 3.8" (columns d (mm), σ∞ (MPa), STDV (MPa), CV(%))
>
> Table 8 (PDF p.46), numerical prediction: "2 555.7 553.6 -0.4 | 4 480.6 463.0 -3.7 | 6 438.7 430.0 -2.0 | 8 375.7 415.0 +10.5 | 10 373.7 405.6 +8.5"
>
> Model details: "ABAQUS four-node S4 shell elements"; "The diﬀerence between the working and reference temperatures used to calculate the residual thermal stresses was −155◦C"; "the loading rate used in the experiments, 2mm/min" (PDF p.17)

DERIVED: laminate thickness = 24 × 0.131 = 3.144 mm (nominal). The paper uses the measured thickness t_L, which is not tabulated.

### 6b. Second OHT set (T300/1034-C)

**Source:** NASA/TM-2006-214282, Maimí, Camanho, Mayugo and Dávila: https://ntrs.nasa.gov/api/citations/20060008658/downloads/20060008658.pdf, PDF pp.34-36.

> Table 1: "E1 146.8, E2 11.4, G12 6.1 (GPa), ν12 0.30"; Table 2 (MPa): "XT 1730.0 XC 1379.0 YT 66.5 YC 268.2 SL 58.7"
>
> "the temperature change is ∆T = −152◦C"
>
> Table 5 "Predicted and measured failure stress, σN (MPa)": "[0◦/[±45◦]3/90◦3]s 235.8 225.5 -4.4 | [0◦/[±45◦]2/90◦5]s 185.8 192.4 3.7 | [0◦/ ± 45◦/90◦7]s 160.0 139.3 -12.9" (columns Experimental [59], Predicted, Error %)
>
> "σN = P u/(wt) = 9.71P u"
>
> "the maximum element size that avoids lowering the strength is 0.508 mm. The mesh in the vicinity of the hole ... consist of elements with sizes ranging from 0.127 mm. (hole edge) to 0.635 mm. (specimen edge)."

The specimen dimensions are only in that report's Figure 11, which is not readable as text. NOT FOUND as numbers.

**App use.** Notched-strength validation: OHT11 to OHT9, with d = 2 to 10 mm and w/d = 6. The measured σ∞ values are 555.7, 480.6, 438.7, 375.7 and 373.7 MPa.

---

## 7. Fracture energies for damage evolution

**IM7-8552.** Camanho et al. 2007, URL as in section 6.

> Table 3 "Measured fracture energies for transverse fracture for IM7-8552 (kJ/m2)": "G2+ 0.2774" (STDV 0.0246); "G6 0.7879" (STDV 0.0803) (PDF p.41)
>
> Table 5 "Fracture energies for longitudinal fracture for IM7-8552 (kJ/m2)": "G1+ 81.5" (STDV 6.1); "G1- 106.3" (STDV 2.2) (PDF p.43)
>
> "These energies were measured using the Compact Tension (CT) and Compact Compression (CC) tests in cross-ply laminates proposed by Pinho et al." (PDF p.6)

**T300 family.** NASA/TM-2006-214282, URL as in section 6b, PDF p.35:

> "Table 3 Fracture toughness (N/mm.). G2+ 0.23 | G6 0.46 | G2− 0.76 | G1+ 89.83 | G1− 78.27"
>
> "The components of the fracture toughness associated with matrix cracking used in the model were measured by Shahid and Chang [60] for T300/934 carbon-epoxy laminates. The components of the fracture toughness associated with longitudinal tensile and compressive fracture used were obtained by Pinho [28] for a carbon-epoxy composite using the same ﬁber type (T300/913)."

**Mapping to Abaqus names.** G1+ → G_ft, G1− → G_fc, G2+ → G_mt, G2− → G_mc, and G6 is mode II shear. 1 kJ/m² = 1 N/mm.

**Not found.** For IM7-8552, the open preprint gives no matrix-compression energy G2−.

**App use.** Default G_c values: the IM7-8552 preset uses 81.5 / 106.3 / 0.2774 N/mm, and G_mc is user-set. The T300 preset uses 89.83 / 78.27 / 0.23 / 0.76 N/mm.

---

## 8. Membrane theory of shells of revolution under internal pressure

**Source:** M. H. Jawad, *Stress in ASME Pressure Vessels, Boilers, and Nuclear Components*, ch. 1. This is a free publisher excerpt: https://catalogimages.wiley.com/images/db/pdf/9781119259282.excerpt.pdf. Page numbers are the book's printed numbers.

**Radii (p.2):**

> "Define r (Figure 1.3) as the radius from the axis of rotation to any given point o on the surface; r1 as the radius from point o to the center of curvature of the meridian; and r2 as the radius from the axis of revolution to point o, and it is perpendicular to the meridian. Then from Figure 1.3, r = r2 sinϕ, ds = r1dϕ, and dr = dscosϕ (1.1)"

**Equilibrium (p.7):**

> "Nθ/r2 + Nϕ/r1 = pr (1.9)"
>
> Sphere: "Nϕ = Nθ = PR/2 = PD/4 (1.13)"

**Ellipsoid (pp.16-17)** **[read from rendered page for 1.17-1.22]**:

> "Nϕ = pr2/2 (1.16)"
>
> "From Eq. (1.9), Nθ = pr2 (1 − r2/(2r1)). (1.17)"
>
> "r1 = a²b²/(a²sin²ϕ + b²cos²ϕ)^(3/2), r2 = a²/(a²sin²ϕ + b²cos²ϕ)^(1/2)"
>
> "Nϕ = (pa²/2) · 1/(a²sin²ϕ + b²cos²ϕ)^(1/2) (1.18)"
>
> "Nθ = (pa²/2b²) · (b² − (a² − b²)sin²ϕ)/(a²sin²ϕ + b²cos²ϕ)^(1/2) (1.19)"
>
> Apex: "Nϕ = Nθ = Pa²/2b (1.20)"; 2:1 head: "Nϕ = Nθ = 0.5PD (1.21)"
>
> "Equation (1.18) for the longitudinal force, Nϕ, is always in tension regardless of the a/b ratio. Equation (1.19) for Nθ on the other hand gives compressive circumferential forces near the equator when the value a/b ≥ √2."
>
> Example 1.4 (2:1 head, p.18): "At the equator, ϕ = 90, and from Eqs. (1.18) and (1.19), Nϕ = Pa/2 and Nθ = −Pa"

**Torispherical head (p.16):**

> "an ASME equivalent 2 : 1 ellipsoidal head. It consists of a spherical segment with R = 0.9D and a knuckle with r = 0.17D where D is the base diameter of the head. Figure 1.13 shows a shallow head (2.96 : 1 ratio) referred to as flanged and dished (F&D) head consisting of a spherical segment with R = D and a knuckle section with r = 0.06D."

**Knuckle compression.** I found no open source with an explicit knuckle equation. Supporting quote: CERN lecture slides (Scapin, "Pressure vessel theory"), https://indico.cern.ch/event/1326947/contributions/5926449/attachments/2868724/5023745/Scapin_II.pdf, slide 12:

> "Example: torospherical | INTERNAL PRESSURE | Toroidal link between the sphere and the cylinder to simulate ellipsoidal head | Buckling in the toroidal region"

DERIVED, not quoted: apply Eq. 1.17 in the knuckle with r1 = knuckle radius r and r2 = distance along the normal to the axis. Nθ < 0 wherever r2 > 2r. At the knuckle-to-cylinder tangent, r2 = D/2, so Nθ = (pD/2)(1 − D/(4r)). For r = 0.06D this is −3.17·pD/2. For r = 0.17D it is −0.47·pD/2. In the crown sphere, r1 = r2 = R and Nϕ = Nθ = pR/2.

**App use.** Membrane resultants N_ϕ and N_θ for pressurised composite heads and domes are fed into per-ply CLT checks. A compressive-hoop warning should be raised for ellipsoidal heads with a/b ≥ √2 and in torispherical knuckles.

---

## 9. Ply-discount progressive failure method

**Source:** D. W. Sleight, NASA/TP-1999-209107, "Progressive Failure Analysis Methodology for Laminated Composite Structures": https://ntrs.nasa.gov/api/citations/19990052628/downloads/19990052628.pdf. The text layer is scanned OCR, and obvious OCR glyph errors are shown in [brackets].

> "If failure is detected in a particular lamina of the composite material, the properties of that lamina must be adjusted according to a material property degradation model. ... Most of these material degradation models belong to one of three general categories: instantaneous unloading, gradual unloading, or constant stress at ply failure" (PDF p.13)
>
> "One of the most common methods used for degradation of material properties is the ply-discount theory [19] which belongs to the instantaneous unloading category. In this method, one or more of the elastic material properties of a lamina are set to equal zero or a small fraction of the original value once failure is detected." (PDF p.14)
>
> "With this method, one or more of the material properties (or constitutive components) of a location with failures are set equal to zero or reduced to a fraction of the original values. It is assumed that the material degradation is restricted to the ply that fails." (PDF p.22)
>
> "In Option l, when fiber failure is detected, the moduli E_1 [E11] and the Poisson's ratio vz2 [ν12] are degraded. Similarly for matrix failure, the moduli F-,22 [E22] and the Poisson's ratio vt2 [ν12] are degraded. The Poisson's ratio v,2 [ν12] is reduced to zero if a failure occurs in both of these options to allow the constitutive matrix for the lamina to remain symmetric. Finally for shear failure, only the shear modulus G_2 [G12] is degraded." (PDF p.22)
>
> Table 3, "Material Degradation for Hashin's and Christensen's Failure Criteria" (PDF p.23):
> - Fiber Failure: induced failure "Shear"; degraded "E11, G12, ν12".
> - Matrix Failure: induced failure "Shear"; degraded "E22, G12, ν12".
>
> Ultimate load procedure (PDF p.8): "This iterative process of obtaining nonlinear equilibrium solutions each time a local material model is changed is continued until no additional lamina failures are detected. The load step is then incremented until catastrophic failure of the structure is detected as determined by the progressive failure methodology."
>
> "the nonlinear analysis procedure described earlier is then used to re-establish equilibrium at the same load level for the composite structure with localized failures. ... Once obtained, checks for subsequent lamina failures are necessary." (PDF p.15)

**App use.** This is the ply-discount option:

- On fibre failure, set E11, G12 and ν12 to zero (or a small fraction).
- On matrix failure, set E22, G12 and ν12 to zero (or a small fraction).
- Re-solve at the same load until no new ply fails, then increment the load.
- The last-ply (ultimate) load is the load at which the structure can no longer reach equilibrium, i.e. the stiffness becomes singular or all plies have failed.

---

## 10. Characteristic element length (crack band) and snap-back limit

**Source:** NASA/TM-2006-214282, URL as in section 6b, PDF pp.25-30.

> "Baˇzant's crack band model [26] assures the objective response of the global ﬁnite element model by regularizing the computed dissipated energy using a characteristic dimension of the ﬁnite element and the fracture toughness: gM = GM/l∗, M = 1+, 1−, 2+, 2−, 6 (29) where GM is the fracture toughness, gM is the energy dissipated per unit volume, and l∗is the characteristic length of the ﬁnite element." (PDF pp.25-26; ref. [26] is "Baˇzant Z. P., Oh B. H., Crack band theory for fracture of concrete")
>
> "For square elements, with an aspect ratio approximately equal to one, the characteristic element length can be approximated by ... l∗= √AIP/cos (γ) (30) where |γ| ≤45o is the angle of the mesh lines with the crack direction and AIP is the area associated at each integration point. For an unknown direction of crack propagation, the average of this expression can be used, ¯l∗ = 1.12√AIP." (PDF p.26)
>
> "If the crack propagation is aligned with the mesh lines, the characteristic length must be the square root of the area corresponding to an element integration point, i.e., γ = 0. For triangular elements, the typical characteristic length is determined by the expression: l∗= 2√(AIP/√3) (31)" (PDF p.26)
>
> "The crack band model assumes that the failure process zone can be represented by a damaged ﬁnite element zone of one element width." (PDF p.26)
>
> "Critical ﬁnite element size. The constitutive model must not lead to a local snap-back in the stress-strain relation. In other words, the elastic energy of an element at the onset of localization, which is X²M (l∗)² t/(2EM) with M = 1±, 2±, 6, must be lower than or equal to the fracture energy, GMl∗t. Therefore, the maximum size for the ﬁnite element for each damage law M is: l∗ ≤ 2EMGM/X²M, M = 1±, 2±, 6 (40)" (PDF pp.29-30)
>
> "The snap-back in the constitutive model can be avoided by reducing the corresponding strength [26] while taking the parameter AM to inﬁnity: XM = √(2EMGM/l∗) (41)" ... "In the regions of stress concentrations, where crack initiation is likely to take place, the mesh should be suﬃciently reﬁned to avoid any adjustment of the material properties." (PDF p.30)
>
> Closed forms for the exponential law (PDF p.28): "A1+ = 2l∗X²T/(2E1G1+ − l∗X²T) (38)"; "A6 = 2l∗S²L/(2G12G6 − l∗S²L) (39)"

The same reference is used in Camanho et al. 2007 (PDF p.15): "An eﬀective solution to assure objective solutions consists of using a characteristic length of the ﬁnite elements (l∗) in the deﬁnition of the constitutive model [42]", where [42] is "Baˇzant, Z.P. and Oh, B.H. Crack band theory for fracture of concrete."

**Snap-back limits for the sourced materials (all DERIVED from Eq. 40 and the quoted data):**

| Material | Mode | Inputs | l* limit |
|---|---|---|---|
| IM7-8552 | Fibre tension | E1 = 171 420 MPa, G1+ = 81.5 N/mm, XT = 2326.2 MPa | ≈ 5.16 mm |
| IM7-8552 | Matrix tension | E2 = 9080 MPa, G2+ = 0.2774 N/mm, YT(UD) = 62.3 MPa | ≈ 1.30 mm |
| IM7-8552 | Matrix tension, in-situ | YT = 160.2 MPa | ≈ 0.196 mm |

The TM's own T300/1034-C result is "the maximum element size that avoids lowering the strength is 0.508 mm" (section 6b).

**App use.**

- L_c = √A for quadrilateral shells. Use 1.12√A when the crack direction is unknown, and 2√(A/√3) for triangles.
- Warn when L_c > 2E·G_c/X² for any mode. In that case, offer either mesh refinement or the strength reduction X = √(2EG/L_c).
- Note that Abaqus (section 2) uses L_c = √(area) for shells.

---

## Not found / gaps (summary)

1. **WWFE ply thicknesses.** These come from the Part A paper, which is paywalled. The only open figure is the 1.1 mm total for the [0/±45/90]s AS4/3501-6 laminate.
2. **WWFE experimental numbers** for the (±55) E-glass/MY750 biaxial tubes, the (0/90) E-glass/MY750 cross-ply, and the ±45 shear test. Open sources show these only as plots.
3. **A p⊥⊥(−) value for CFRP/GFRP as a stand-alone recommended number.** Open sources only give the coupling formula. The LibreTexts recommended-range table did not come through in the extracted text.
4. **An explicit statement of δ_f = 2G_c/σ_eq0 on the Abaqus page itself.** The Abaqus page only gives the triangle-area statement. The explicit formula is from Deng et al. 2015.
5. **Matrix-compression fracture energy G2− for IM7-8552** in the open preprint.
6. **OHT specimen length and the T300/1034-C specimen width.** These are in figures only.
7. **An explicit torispherical knuckle hoop-stress equation** in an open source. The knuckle value in section 8 is derived from Eq. 1.17.
8. **L_c for solid elements** in the Abaqus fibre-composite model, which requires plane-stress elements.

---

## 11. How the app uses these (implementation notes, C6 / B16, 2026-12-13)

Written by the implementer, not quoted. Where the app had to choose something the sources do not fix, it says so.

- **Effective stress in the criteria.** σ̂ = Q0 (ε11, ε22, γ12): the stress the undamaged ply would carry at the current strain (equals Mσ of section 1 for the MLT stiffness of section 2). The through-thickness stresses of a solid element do not enter the criteria (plane-stress criteria, as section 1 requires).
- **Shear strain in the equivalent displacements (section 2).** The engineering shear strain γ12 is used together with τ12, so that σ_eq δ_eq / L_c² is the strain-energy density rate of the mode (the work-conjugate pair). The Abaqus page writes ε12 without saying which; with τ12 = 0 (all closed-form benchmarks) the choice does not matter.
- **Initiation values δ0, σ0.** Taken on the initiation surface for the current strain direction: the current δ_eq and σ_eq times the mode's load factor (1/√F for the three quadratic modes; the root of the matrix-compression quadratic for that mode). δ_f = 2 G_c / σ0 (Deng et al., section 2).
- **Crack band (section 10, eqs. 40-41).** An element whose L_c exceeds 2 E G / X² for a mode starts that mode at X = √(2 E G / L_c); E = E1 for the fibre modes, E2 for the matrix modes. L_c: triangles (membrane jobs) 2√(A/√3) (eq. 31); tetrahedra: the cube root of the element volume - an assumption, no source gives L_c for solid elements (gap 8); or a length given in the Damage panel.
- **3-D solids.** The damaged compliance of section 2 in the plane of the ply, with S33 = 1/E3, S13 = -ν13/E1, S23 = -ν23/E2 undamaged, 1/((1-d_m) G23) and 1/((1-d_s) G13) for the transverse shears. Under σ33 = τ13 = τ23 = 0 the in-plane response is exactly section 2's.
- **Ply discount (section 9).** Fibre failure: d_f = 1 - 1e-6 in tension and compression (E11, and through the MLT stiffness ν12 and, by d_s, G12); matrix failure: d_m the same (E22, ν12, G12). A failed mode stays failed; every mode that the same load brings to failure fails at that load (cascade) before the load grows; the ultimate (last-ply) load is the largest load reached.
- **IM7-8552 matrix-compression energy.** Not in the open preprint (gap 5): the app's IM7-8552 energy preset uses G6 = 0.7879 kJ/m² (the measured in-plane shear value) for G_mc - an assumption, stated in the panel's preset name.
- **WWFE ply data not given openly** (gap 1): the [0/±45/90]s AS4/3501-6 laminate uses eight equal plies of 1.1/8 mm; E3 = E2, G13 = G12, ν13 = ν12, G23 = E2 / (2 (1 + ν23)) with ν23 = 0.4 (the "Through thickness" Poisson ratio of section 4a) - these do not enter the uniform in-plane results.
- **Open-hole tension (section 6).** The app models the [90/0/±45]3s laminate as a membrane with one ply per orientation of 6 × 0.131 mm (in a membrane the order of the plies does not matter), in-situ strengths of a thin embedded ply (Table 4: YT 160.2, SL 130.2) and S_T = 75.3 MPa. Since the 2026-12-14 follow-up (section 12): exponential softening (TM eq. 33) and the residual thermal stress of −155 °C, as the paper. Specimen length: not given (gap 6) - the model is 2w long.
- **Domes (section 8, B16).** The membrane resultants are compared at the mid-surface; the meridional resultant is checked by the exact axial equilibrium of the cap, ∫σ_φ ρ ds = p ρ_i² / (2 sin φ) (statics, DERIVED here from the free-body of the cap: any wall thickness), which holds where the shell carries no transverse shear.

---

## 12. Open-hole tension accuracy (C6 follow-up, 2026-12-14): the paper's damage laws, residual stress, solution

The open-hole benchmark (D6) gave 548.0 MPa on both solvers against the test's 438.7 MPa. The quotes below are what the
follow-up relied on. Sources, read with PyMuPDF from the PDF text layers (equations re-read on the rendered pages where
marked):

- **[C07]** Camanho, Maimí, Dávila, "Prediction of size effects in notched laminates using continuum damage mechanics",
  NASA NTRS preprint (accepted in Composites Science and Technology, 21 February 2007):
  https://ntrs.nasa.gov/api/citations/20070035071/downloads/20070035071.pdf (the same paper as section 6).
- **[TM06]** Maimí, Camanho, Mayugo, Dávila, "A thermodynamically consistent damage model for advanced composites",
  NASA/TM-2006-214282: https://ntrs.nasa.gov/api/citations/20060008658/downloads/20060008658.pdf - reference [19] of
  [C07], where [C07] points for the damage laws ("The specific damage evolution laws for each damage variable are
  presented in [19], [39]-[44]", [C07] PDF p.15).
- **[W11]** H. F. Walker, "Anderson Acceleration: Algorithms and Implementations", Worcester Polytechnic Institute
  Mathematical Sciences Department Research Report MS-6-15-50, June 2011:
  https://users.wpi.edu/~walker/Papers/anderson_accn_algs_imps.pdf

### 12a. The damage laws of the paper's model are exponential

> "The exponential damage evolution laws proposed by the authors [19],[39],[44] are expressed in the following general
> form: dM = 1 − 1/fN(rN) exp{AM [1 − fN(rN)]} f(rK) (27) where the function fN(rN) is selected to force the softening
> of the constitutive relation and it is taken as being independent of the material. The term f(rK) represents the
> coupling factor between damage laws and elastic threshold domains." ([C07] PDF p.15)

> "The regularization of the energy dissipated is performed by integrating the rate of energy dissipation for each
> failure mode. The energy dissipated in each failure mode must be independent of the element size, and must be equal
> to the fracture energy measured in the experiments: ∫1^∞ ∂G/∂dM ∂dM/∂rM drM = GM/l∗, M = 1+, 1−, 2+, 2−, 6 (28)"
> ([C07] PDF p.16)

The specific laws, **[read from rendered page]** ([TM06] PDF p.27, printed p.23):

> "The damage evolution laws for each damage variable are:
> d1+ = 1 − (1/r1+) exp[A1+(1 − r1+)]
> d1− = 1 − (1/r1−) exp[A1−(1 − r1−)] f(A±1, r1+)
> d2+ = 1 − (1/f2+(r2+)) exp[A2+(1 − f2+(r2+))]
> d2− = 1 − (1/r2−) exp[A2−(1 − r2−)]
> d6(r2+) = 1 − (1/r2+) exp[A6(1 − r2+)] (33)"

> "The energy dissipated per unit volume for uniaxial stress conditions is obtained by integrating the rate of
> dissipation, equation (18): gM = ∫0^∞ YM ḋM dt = ∫1^∞ ∂G/∂dM ∂dM/∂rM drM (36)" ... "Applying the crack band model,
> equation (29): ∫1^∞ ∂G/∂dM ∂dM/∂rM drM = GM/l∗ (37)" ([TM06] PDF p.27)

> "It is possible to obtain analytical closed form solutions for two of the equations (37): A1+ = 2l∗X²T/(2E1G1+ −
> l∗X²T) (38) A6 = 2l∗S²L/(2G12G6 − l∗S²L) (39) The remaining parameters, A2± and A1−, are calculated numerically
> using the algorithm presented in Appendixes A and B." ([TM06] PDF p.28)

The thresholds rN start at 1: "The elastic domain thresholds rN (N = 1+, 1−, 2+, 2−) take an initial value of 1 when
the material is undamaged, and they increase with damage." ([C07] PDF p.13); for fibre tension the loading function is
"φ1+ = E1/XT ε11 = (σ̃11 − υ12σ̃22)/XT (19) where the effective stress tensor σ̃ is computed as σ̃ = H0^−1 : ε. H0 is
the undamaged compliance tensor." ([C07] PDF p.13) - so for one stress component r = ε/ε0 = δ/δ0.

**DERIVED (how the app uses it).** The app keeps its own initiation (Hashin) and equivalent displacements (section 2)
and offers the [TM06] law in place of the linear one, per mode: d = 1 − (1/r) exp[A(1 − r)] with r = δ_eq/δ_eq^0.
For one stress component the stress is then σ = (1 − d) E ε = X exp[A(1 − r)], and the energy per unit crack area is
X δ0/2 + X δ0/A. Setting it equal to G (the linear law's δ_f = 2G/X, section 2) gives A = 2δ0/(δ_f − δ0) =
2 σ0 δ0 / (2G − σ0 δ0); with δ0 = l∗X/E this is exactly [TM06] eq. 38 (A1+ = 2l∗X²/(2EG − l∗X²)). The initial
softening slope dσ/dε at r = 1 is −A E for the exponential law and −X² l∗ E/(2GE − X² l∗) for the linear one: the
exponential law starts twice as steep for the same energy. The snap-back limit is the same for both laws (A > 0 ⟺
l∗ < 2EG/X², [TM06] eq. 40, section 10); a lowered strength X = √(2EG/l∗) gives δ_f = δ0, i.e. A → ∞ (eq. 41).
What the app does NOT take from [TM06]: the LaRC03/04 activation functions φN, the threshold coupling of r1+ with φ1−
and of r2+ with φ2− (eqs. 24, 26), the separate shear damage d6(r2+) regularised by G6 and SL (eqs. 28, 33, 39) - the
app's shear damage stays the MLT product of section 2 - and the d1− coupling f(A±1, r1+) (eq. 35).

### 12b. Residual thermal stresses

> "The difference between the working and reference temperatures used to calculate the residual thermal stresses was
> −155◦C. An implicit dynamic analysis was subsequently performed, and the loading rate used in the experiments,
> 2mm/min, was also applied to the numerical models. The use of an implicit dynamic finite element model enables the
> prediction of the load drop that occurs when the specimens fail catastrophically." ([C07] PDF p.17)

> "The strain tensor is equal to the derivative of the complementary free energy density with respect to the stress
> tensor: ε = ∂G/∂σ = H : σ + α∆T + β∆M (14)" ([C07] PDF p.12), with the free energy of eq. (13) containing
> "+ (α11σ11 + α22σ22) ∆T + (β11σ11 + β22σ22) ∆M" ([C07] PDF p.11), and "The coefficients of thermal expansion were
> measured using a dilatometer and the resulting values are α11 = −5.5 × 10−6 /◦C for the longitudinal direction, and
> α22 = 25.8 × 10−6 /◦C for the transverse direction." ([C07] PDF p.4). "the effects of damage on the coefficients of
> thermal expansion are neglected." ([C07] PDF p.11)

**DERIVED (CLT with a free thermal strain).** Each ply's mechanical strain is its total strain minus (α1ΔT, α2ΔT, 0)
in the ply axes (eq. 14), so the laminate resultant is N = A ε0 − N_T with N_T = Σk tk T_k^T Q_k (α1ΔT, α2ΔT, 0)
(damaged Q_k in the damage models). The free laminate after curing has N = 0: ε0 = A⁻¹ N_T. For a cross-ply or any
laminate of equal plies symmetric in the plane (equal strains in x and y): ε_L = ΔT ((Q11 + Q12)α1 + (Q12 + Q22)α2) /
(Q11 + 2Q12 + Q22) and in every ply σ11 = −σ22 = (Q11 + Q12) ε_L − (Q11 α1 + Q12 α2) ΔT. For IM7-8552 (E1 171.42,
E2 9.08, G12 5.29 GPa, ν12 0.32) and ΔT = −155 °C: ε_L = +5.404e-4 (the quasi-isotropic laminate expands on cooling
because α11 < 0), σ11 = −40.53 MPa and σ22 = +40.53 MPa in every ply - a quarter of the in-situ transverse strength
160.2 MPa and two thirds of the unidirectional 62.3 MPa. The temperature change is applied first with no load (the
part expands freely: the driven faces move with no reaction), then the load grows; the ply stresses are then affine in
the load factor, and the first failure is where that straight path in stress space leaves the criterion (each Hashin
mode is a convex quadratic along it, each Puck mode convex: one exit).

### 12c. The equilibrium iterations (secant, Anderson-accelerated)

> "Suppose we want to solve x = g(x) for some g : IRn → IRn." ... "We define ∆fi = fi+1 − fi for each i and set
> Fk = (∆fk−mk, . . . , ∆fk−1). Then the least-squares problem is equivalent to min γ ∥fk − Fkγ∥2" ... "xk+1 = g(xk)
> − Σ γ(k)i [g(xk−mk+i+1) − g(xk−mk+i)] = g(xk) − Gkγ(k), where Gk = (∆gk−mk, . . . , ∆gk−1) with ∆gi = g(xi+1) −
> g(xi) for each i." ... "Algorithm AA: Anderson Acceleration. Given x0 and m ≥ 1. Set x1 = g(x0). For k = 1, 2, . . .
> Set mk = min {m, k}. Determine γ(k) that solves minγ ∥fk − Fkγ∥2. Set xk+1 = g(xk) − Gkγ(k)." ([W11] PDF pp.1-2,
> fi = g(xi) − xi)

**App use.** g(u) = K(d(u))⁻¹ f is the secant step of the damage solvers (the damaged stiffness of the current iterate);
both solvers mix the last m = 5 iterates this way and restart the history when the residual grows by more than 2 x.
Acceleration only changes how fast the iterations reach the solution, not the solution: a step counts as converged
only when the secant step itself changes the displacements by less than the tolerance and no damage variable by more
than dtol. The plain secant iterations of the first C6 version stalled close to limit points: the open-hole run's
reported peak (548.0 MPa) was an unconverged step (the last converged step carried 534.1 MPa), and the CLT reference of
D5 stopped at 879.4 N/mm for the quasi-isotropic laminate whose limit load is 996.6 N/mm (the first maximum of its
strain-controlled curve).

### 12d. Other numbers of [C07] used as checks

> "For a hole diameter of 2 mm, the application of the maximum stress criterion results in an error of -49.1%."
> ([C07] PDF p.19) - DERIVED: 555.7 × (1 − 0.491) = 282.9 MPa, the same for every hole size at w/d = 6 ([C07] eq. 5,
> "the application of the maximum stress criterion results in the same strength prediction for different hole
> diameters when the d/w ratio is held constant", PDF p.9). The app's first failure (0 deg fibre, Hashin, no residual
> stress) of the d 6 mm coupon is at 282.1 MPa.

> "The models simulate the fracture process from the onset of damage up to structural collapse." and "Delamination is
> not simulated by the model." ([C07] PDF p.17)

The paper's mesh near the hole and its element size are not given (only "ABAQUS [45] four-node S4 shell elements",
[C07] PDF p.17; the mesh-objectivity study of a [90]24 notched specimen used "6 and 20 elements along the fracture
plane", PDF p.16).

### 12e. Viscous regularisation (why the open-hole runs need it)

The source is section 2 (Abaqus, quoted there): "d_v' = (1/η)(d − d_v), where η is the viscosity coefficient
representing the relaxation time of the viscous system"; "the damaged response is σ = C_d ε with C_d using the viscous
damage values"; a small viscosity "usually helps improve the rate of convergence of the model in the softening regime."

**DERIVED (how the app integrates it).** One backward-Euler step of pseudo-time Δt from the last converged state:
d_v = (d_v,old + (Δt/η) d) / (1 + Δt/η), never decreasing, d = the rate-independent damage of the current strain.
Pseudo-time = the driver divided by its end value (the whole load ramp is 1), so η is a fraction of the ramp. Held at a
constant strain, d_v approaches d by the factor 1/(1 + Δt/η) per step (with Δt = η: 1/2, 3/4, 7/8, ... of d - checked
in the code to the last digit).

Why it is needed in the open-hole runs: the in-situ transverse strength (160.2 MPa) with G2+ = 0.2774 N/mm puts the
matrix modes of the fine elements (Lc 0.15-0.18 mm) close to the snap-back limit 0.196 mm, so their exponential A is
6.5 to 30 - each matrix crack drops its stress almost at once. A crack that pops in is a local snap-back of the
structure: next to the last equilibrium there is no static one at a slightly larger displacement, and halving the
step does not help (the 2026-12-14 run without viscosity crawled from 0.3660 to 0.3669 mm in halved steps and then
failed; later steps failed while the load still rose). [C07] went through such events with an implicit DYNAMIC
analysis ("The use of an implicit dynamic finite element model enables the prediction of the load drop that occurs
when the specimens fail catastrophically", PDF p.17); the quasi-static counterpart is the viscous regularisation: with
a halved step Δt/η falls and the step converges, while η → 0 is the rate-independent law (D4: η = 1e-4 gives the
rate-independent curve; η = 0.03 lifts a single ply's peak by 2.3 %).

**The rate effect is not small in an open hole** (measured 2026-12-14, scikit-fem, d 6 mm coupon, 1.0 mm
elements, every element at the lowered strength): η = 1e-2 / 3e-3 / 1e-3 of the ramp gave 602.1 / 493.8 /
465.6 MPa. DERIVED reading: the final crack runs across the ligament element by element, and with viscosity
each element needs a few η of pseudo-time to lose its stiffness - the crack speed is limited, so the load keeps
rising while the crack crosses N elements, by about K_el N η x_end (K_el ≈ 97 kN/mm, x_end = 1.15 mm: some kN for
N = 10-30 at η = 1e-3). Much of that came from the far field, where every coarse element had the lowered strength:
the viscosity delayed its cracking. With the lowered strength only in the fracture zone (the far field keeps its
strength and stays undamaged), η = 1e-3 / 3e-4 / 1e-4 gave 495.5 / 479.4 / ≈ 499 MPa - no trend below 1e-3, a
spread of about ±2-3 % from the path of the unstable crack growth. The open-hole benchmark uses η = 1e-3.

### 12f. Element size: the crack band must be able to localise (DERIVED, and what the paper's mesh shows)

The crack band model "assumes that the failure process zone can be represented by a damaged finite element zone of one
element width" (section 10, TM PDF p.26). In a multidirectional laminate modelled as one membrane (every ply in every
element) that only happens if the softening of the 0 deg plies overcomes the stiffness of the rest of the laminate:
the band's tangent A E1 t0/t (exponential law, initial slope per ply −A E1, 0 deg plies a quarter of the thickness)
must exceed the uniaxial modulus of the laminate without its 0 deg fibres. CLT for [90/0/±45] IM7-8552 (the app's
clt.py): without the 0 deg fibres E_x = 21.9 GPa with every matrix intact, 14.3 GPa with every matrix cracked; so
A ≥ 0.33-0.51, and with A = 2 l* X_T² / (2 E1 G1+ − l* X_T²) (TM eq. 38): l* ≥ 0.74-1.05 mm. At l* = 0.15 mm
(A = 0.060, slope −2.6 GPa) the fibre damage cannot localise: in the 2026-12-14 runs with 0.15 mm triangles the 0 deg
fibre damage at the peak of the d 6 mm coupon was spread evenly (d ≈ 0.55) over |x| ≤ 0.7 mm, the strip where the
off-axis matrix had cracked - about ten element rows, each dissipating G1+ - and the strength rose with refinement
(d 2 mm: 644.7 / 658.7 / 701.9 MPa at 1.0 / 0.5 / 0.15 mm; d 6 mm: 488.5 / 524.3 MPa at 1.0 / 0.5 mm).

Camanho et al.'s own mesh agrees with this: their Fig. 11 ("Evolution of fiber fracture in the top 0° ply for the
specimen OHT9", [C07] PDF p.35) **[read from rendered page]** shows a half model whose ligament band is meshed with
quadrilaterals about 0.83 mm along the load and 0.32 mm across (measured on the page against the 10 mm hole), and the
fibre fracture at the hole edge in one row of them. The open-hole benchmark therefore meshes the fracture zone with
1.0 mm triangles (characteristic length 2 √(A/√3) ≈ 1 mm, eq. 31), the smallest size that localises.

Caveat (what the paper does not say). [TM06] defines the characteristic length from the area of an integration
point: "l∗ = √AIP / cos(γ) (30) where |γ| ≤ 45° is the angle of the mesh lines with the crack direction and AIP is
the area associated at each integration point"; "If the crack propagation is aligned with the mesh lines, the
characteristic length must be the square root of the area corresponding to an element integration point, i.e.,
γ = 0." ([TM06] PDF p.26). For the four-point S4 elements [C07] used ("four-node S4 shell elements", PDF p.17) of
about 0.83 x 0.32 mm that gives l∗ ≈ √(0.27/4) ≈ 0.26 mm - below the 0.74 mm derived above. Their model differs
from the app's (LaRC04 activation, threshold coupling, a separate shear damage d6(r2+) with G6, implicit dynamics),
and the paper does not say how its fibre damage localised at that size; the derivation above is for the app's model.
The same page adds: "A more accurate measure of the characteristic element length would be obtained using the
element projections for both possible crack directions, transverse and longitudinal" and "When the crack
propagation path can be estimated in advance, it is recommended to align the mesh with the direction of crack
propagation because cracks tend to evolve along the mesh lines." ([TM06] PDF p.26)
Tried 2026-12-14 (scikit-fem, d 6 mm): crack-aligned elements 0.91 mm along the load by 0.25 mm along the ligament
(the mesh made in stretched coordinates), the characteristic length set to the extent across the crack (1.0 mm),
everything else as the benchmark: the strength rose to at least 521.3 MPa (still rising at 0.617 mm when the run
was stopped; every step converged) against 495.5 with the 1.0 mm triangles - finer resolution of the hole-edge
gradient along the ligament does not explain the gap of 12g; not kept.

### 12g. Outcome (D6 / D6S, 2026-12-14) and the gap that remains (DERIVED)

Both solvers, the 1.0 mm fracture zone of 12f, exponential softening, ΔT −155 °C, η = 1e-3 (12e); far-field strength
in MPa (test [C07] Table 7; the paper's model [C07] Table 8):

| d (mm) | test | [C07] model | scikit-fem | FEniCSx | against the test |
|---|---|---|---|---|---|
| 2 | 555.7 | 553.6 | 632.7 | 632.7 | +13.8 % |
| 4 | 480.6 | 463.0 | 548.7 | 548.0 | +14.2 % |
| 6 | 438.7 | 430.0 | 495.5 | 497.0 | +12.9 % |
| 8 | 375.7 | 415.0 | 487.1 | 490.7 | +29.7 % |
| 10 | 373.7 | 405.6 | 457.0 | 458.9 | +22.3 % |

Reading: the app's size effect has the paper model's shape (strength over the d 2 mm strength: 1, 0.867, 0.783,
0.770, 0.722 against 1, 0.836, 0.777, 0.750, 0.733) at a level 13-19 % above it at every diameter; the test drops more
from d 6 to d 8 (−14.4 %) than either model (paper −3.5 %, app −1.7 %), which is why d 8 is the worst case of both.
A uniform offset points at something every diameter shares rather than at the fracture energy (which would matter
more for the large holes): the unnotched strength (the app's CLT gives 890.6 MPa for the cured laminate against the
test's 845.1, +5.4 %, from the ply data alone), the 1.0 mm elements that the localisation of 12f requires (they
smooth the stress concentration at the hole edge), and the parts of the paper's model the app does not have (12a:
LaRC04 activation, threshold coupling, d6(r2+) with G6). Checked and not the cause: the strain-based fibre criterion
of [C07] eq. 19 (φ1+ = E1 ε11/XT = (σ̃11 − υ12 σ̃22)/XT) equals the app's σ̃11/XT within 0.03 % in the 0° plies of this
laminate; the residual stress (no net effect at d 2 mm); the LaRC04 matrix-tension activation φ2+ of [C07] eq. 24
("φ2+ = √((1 − g) σ̃22/YT + g (σ̃22/YT)² + (σ̃12/SL)²) if σ̃22 ≥ 0 ... where g is the fracture toughness ratio
defined as: g = G2+/G6", PDF p.14) in place of Hashin's: 636.4 / 489.9 MPa at d 2 / 6 mm against 644.7 / 488.5
(1.0 mm, coarse elements keeping their strength; not kept in the app); the viscosity below 1e-3 (12e).

### 12h. What controls the open-hole peak (2026-12-15, scikit-fem, d 6 mm, one change at a time; DERIVED)

**Scale check without the damage model.** Finite fracture mechanics (mean stress over a length l and the energy over l
both reached; laminate E 64.5 GPa) gives, for an unnotched strength of 890.6 MPa and a laminate toughness of
61.1 N/mm (three quarters of G1+), 641 / 555 / 499 / 461 / 434 MPa at d 2 / 4 / 6 / 8 / 10 mm: the app's level up to
d 6. With 845.1 MPa and 40 N/mm it gives 573 / 485 / 434 / 402 / 380 MPa: close to the paper's model and the tests.

**Hypothesis tried and refuted.** A crack across the laminate cuts only |cos| of a ply's fibres per unit length, so the
+-45 deg plies might dissipate 1/sqrt(2) of G1+ (fibre modes with the length Lc / |cos|, at most 45 deg, after [TM06]
eq. 30). The strength went from 495.5 to 502.4 MPa, not down. Not kept.

| change from the benchmark | strength (MPa) |
|---|---|
| none | 495.5 |
| G1+ x 0.5 | 405.9 |
| XT x 0.9 | 498.5 |
| G2+ x 5 / G2- x 5 | 484.8 / 496.2 |
| YT x 0.6 / SL x 0.6 / both x 0.6 | 477.7 / 489.4 / 440.9 |
| in-situ strengths of a thin OUTER ply in every ply (101.4 / 107.0) | 470.1 |
| unidirectional strengths in every ply (62.3 / 92.3) | 467.7 |

Reading: the fibre fracture energy controls the peak and the fibre strength does not (the cohesive zone is long
against the hole). Weaker matrix strengths lower it by 1-11 %, but not monotonically: the unidirectional YT is far
below 0.6 x the in-situ one and gives a HIGHER strength than "both x 0.6", so single runs carry a path scatter of
several per cent (12e found +-2-3 %) and 440.9 must not be read as a fit to the test's 438.7. Even the unidirectional
strengths, which are not right for embedded thin plies, stay +6.6 % above the test and +8.8 % above the paper's model.
No sourced input change closes the gap, so nothing was changed and D6S keeps failing at d 8 / 10. What is left is the
paper's model itself (LaRC04 activation with threshold coupling, d6 with G6).

### 12i. The paper's own damage law tried and refuted (2026-12-16, scikit-fem, trial outside the app; DERIVED)

The last untried difference of 12a / 12h: [TM06] eq. 33 for d1+, d2+ and the separate shear damage d6(r2+) regularised
by G6 and SL (eq. 39), one threshold r2+ for transverse and shear damage, the LaRC04 activation phi2+ with g = G2+/G6,
the lowered strengths of eq. 41 per mode. Checked on one point first: strengths exact, G2+ and G6 recovered within
0.1 %. Same coupon, mesh, residual stress and viscosity as D6 / D6S:

| d (mm) | test | [C07] model | app | app with the paper's law |
|---|---|---|---|---|
| 6 | 438.7 | 430.0 | 495.5 | 505.9 (+15.3 %) |
| 8 | 375.7 | 415.0 | 487.1 | 501.2 (+33.4 %) |

It goes the wrong way (shear now spends G6, 2.8 x G2+), so the gap of about 70 MPa to the paper's model is NOT the
damage law. Not built in. What differs still: the paper's S4 elements and mesh, the crack-band width, the measured
thickness (not tabulated), and an effective laminate toughness near 40 N/mm (12h) against three quarters of G1+ = 61.
Do not retry laws or strengths; a next step would have to reproduce the paper's mesh and element.
