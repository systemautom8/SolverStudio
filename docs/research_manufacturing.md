# Research: manufacturing simulation (C5)

Collected 2026-12-14. Every formula or number below is quoted from the page at the URL given. Some
PDF quotes were taken from the text layer, and a few glyphs came out garbled. Where that happened,
the equation is also written out in clean notation and marked "(transcribed)". Notes marked
"(my check)" are my own algebra. They are not quotes and not sources.

---

## A. Casting

### A1. Neumann solution of the Stefan problem

**What it is.** The similarity solution for a phase front in a semi-infinite body with a fixed wall
temperature. The front moves as s = 2 lambda sqrt(alpha t), and lambda is the root of a
transcendental equation.

**One-phase (Wikipedia, wikitext source of the article)**

Quote:
> The Neumann solution, obtained by using self-similar variables, indicates that the position of the boundary is given by `s(t) = 2 \lambda \sqrt{\alpha t}` where `\alpha` is diffusivity, and `\lambda` satisfies the transcendental equation `\beta \lambda = \frac{1}{\sqrt{\pi}}\frac{\mathrm{e}^{-\lambda^2}}{\text{erf}(\lambda)}.` The temperature in the liquid is then given by `T=1-\frac{\text{erf}\left(\frac{x}{2\sqrt{t}}\right)}{\text{erf}(\lambda)}.`

> where `\beta` is the Stefan number, the ratio of latent to ''specific'' sensible heat [...] however it may also be defined as the inverse of this.

URL: https://en.wikipedia.org/wiki/Stefan_problem (read via https://en.wikipedia.org/w/index.php?title=Stefan_problem&action=raw)

The same result with Ste = sensible/latent (RWTH Aachen lecture notes):

Quote:
> `X_m(t) = 2 \sqrt{\alpha} \lambda \sqrt{t}` ... `\lambda \sqrt{\pi} = \frac{Ste}{\text{erf}(\lambda) e^{\lambda^2}}` ... `Ste = \frac{c_p (T_m - T_l)}{L}` ... "the dimensionless Stefan Number, which is the ratio between sensible heat and latent heat."

URL: https://mbd.pages.rwth-aachen.de/courses/cmm/content/script/chapters/phase_change.html

**Two-phase: liquid initially above T_m, solidified against a cold wall (different solid and liquid properties)**

Quote (Mostafavi, Yurkiv, Yarin, Mashayek, arXiv 2608.15941, eqs. 27-29, citing Alexiades):
> The solidification-front position for the two-phase Stefan problem is obtained from the self-similar Neumann solution [32], s(t) = 2λ√(α_s t), (27) where s(t) is the solidification-front location, α_s = k_s/(ρ_s c_p,s) is the thermal diffusivity of the solid phase, and λ is obtained from [32]
> Ste_s / (exp(λ²) erf(λ)) − Ste_l √(α_l/α_s) / (exp(λ² α_s/α_l) erfc(λ √(α_s/α_l))) = λ√π. (28)
> Here, Ste_s = c_p,s(T_m − T_w)/L and Ste_l = c_p,l(T_∞ − T_m)/L are the Stefan numbers of the solid and liquid phases, respectively. The analytical temperature field is then given by [32–34]
> T(x,t) = T_w + (T_m − T_w) erf(x/(2√(α_s t)))/erf(λ), 0 ≤ x ≤ s(t); T_∞ + (T_m − T_∞) erfc(x/(2√(α_l t)))/erfc(λ√(α_s/α_l)), x > s(t). (29)

(transcribed: in the PDF text layer the subscripts s, l, m, w and ∞ came out as the glyphs 6, ", #, - and =. Ref [32] is V. Alexiades, *Mathematical modeling of melting and freezing processes*, 2018.)

URL: https://arxiv.org/pdf/2608.15941

(my check) Equation (28) follows from the Stefan condition ρ L ds/dt = k_s T_x(s−) − k_l T_x(s+) if ρ_s = ρ_l: the liquid term becomes k_l/(ρ L √(α_s α_l)) = c_l √(α_l/α_s)/L. With Ste_l = 0 it reduces to the one-phase equation above.

Second source, same-property two-phase form (Özcan, Kollmannsberger, Jomo, Rank, arXiv 1809.07663, eqs. 22-24):
> The position of the liquid-solid interface is given as X(t) = 2 λ √(α t), (22) where α is the diffusivity of the material and t is the time. The constant λ is computed by solving the following nonlinear equation
> e^{−λ²}/erf(λ) + e^{−λ²}(T_m − T_i)/(erfc(λ)(T_m − T_w)) = λ L √π / (c (T_m − T_w)), (23)
> where L is the latent heat and c is the heat capacity.

(transcribed from the PDF text layer.) The same paper says that Weiner and Boley [37] built an analytical thermal-stress solution on this temperature field.

URL: https://arxiv.org/pdf/1809.07663

| Item | Expression | Units |
|---|---|---|
| Front position | s = 2 λ √(α_s t) | m |
| Ste_s | c_p,s (T_m − T_w)/L | – |
| Ste_l | c_p,l (T_∞ − T_m)/L | – |
| One-phase limit | λ√π = Ste / (e^{λ²} erf λ) | – |

### A2. Metal poured at T_m into a semi-infinite sand mould; Chvorinov's rule

**Mould-controlled limit (Flemings form), from Tavakoli, arXiv 1005.2706, eq. 6-9**

Quote:
> According to [4], the following relation can be obtained by a unidirectional analysis of metal solidification in a low conductivity mold: M_c = V_c/A_c = (2/√π) ((θ_M − θ_∞)/(ρ_c L)) √(k_m ρ_m c_m) √t_s, (6) where M_c is the geometrical modulus of the casting, V_c the casting volume and A_c the casting surface area trough which heat is lost, and θ_M the melting point. Chvorinov's rule is usually expressed as M_c = C √t_s (7) with a constant C > 0.

> According to Flemings [4], the generalized counterpart of Equation 6 for cylindrical and spherical geometries has the following form M_c = V_c/A_c = ((θ_M − θ_∞)/(ρ_c L)) ((2/√π) √(k_m ρ_m c_m) √t_s + n k_m t_s/(2r)), (8) where n = 0, 1 and 2 for plate, cylinder and sphere, respectively, and r is the radius of the casting.

> α_m = k_m/ρ_m c_m is the mold thermal diffusivity.

(transcribed from the PDF text layer. [4] is Flemings, *Solidification Processing*.)

URL: https://arxiv.org/pdf/1005.2706

(my check) Squaring eq. 6 gives t_s = (π/4) [ρ_c L/(θ_M − θ_∞)]² (V/A)² / (k ρ c)_mould, which is B = (π/4)[ρ_m L/(T_m − T_0)]²/(kρc)_mould with n = 2.

**Chvorinov's rule and mould constant with superheat (Wikipedia, wikitext source)**

Quote:
> `t = B \left( \frac{V}{A} \right)^n` Where t is the solidification time, V is the volume of the casting, A is the surface area of the casting that contacts the mold, n is a constant, and B is the mold constant.

> The S.I. unit for the mold constant B is seconds per metre squared (s/m²). According to Askeland, the constant n is usually 2, however Degarmo claims it is between 1.5 and 2.

> `B = \left[ \frac{\rho_\mathrm{m} L}{\left(T _\mathrm{m} - T_0\right)} \right ]^2 \left[ \frac{\pi}{4k\rho c} \right] \left[ 1 + \left(\frac{c_\mathrm{m}\Delta T_\mathrm{s}}{L} \right)^2 \right],` ... ΔT_s = T_pour − T_m = superheat ... k = thermal conductivity of the mold ... ρ = density of the mold ... c = specific heat of the mold ... ρ_m ... density of the metal

URL: https://en.wikipedia.org/wiki/Chvorinov%27s_rule (read via `...&action=raw`)

Caution: Wikipedia's superheat factor is written [1 + (c_m ΔT_s/L)²]. The superheat-as-extra-enthalpy version (H = L + c ΔT) gives (1 + c_m ΔT_s/L)² instead. The AGH formula below uses the (L + c ΔT) form. I did not find a source that settles which form Wikipedia meant.

**Superheat version used with a measured benchmark (Krajewski et al. 2014, eq. 1-2; see A5)**

Quote:
> The measured time of solidification was confronted with the one calculated from the analytical formula (1), [24,25]: √τ_SOL = √π M_C / (2 F_C b_M (T_CRYST − T_Amb)) (L_C + C^liq_C ΔT_OH) (1) M_C and F_C – mass and cooling surface of casting; b_M – coefficient of heat accumulation of mould material is given by the mould thermal conductivity λ_M, heat capacity C_M and density ρ_M: b_M = √(λ_M C_M ρ_M) (2)

(transcribed: the PDF text layer drops the bracket structure. M_C is a mass, so ρ is folded into M_C/F_C.)

URL: https://journals.pan.pl//Content/89162/PDF/10172%20Volume%2059%20Issue%204-24%20paper.pdf.pdf

**Exact similarity solution for mould + solid shell (finite metal conductivity, perfect contact):**
not found in a readable open source. I found only the mould-controlled limit above. The BUET lecture
(Lec B02) refused the connection, and the MIT 3.044 Lec09 PDF returned 404.

### A3. Interface-resistance (h) controlled solidification

Quote (H.K.D.H. Bhadeshia, Cambridge Part IB lecture notes, chill mould):
> For this case, the speed v of the solidification front can be obtained by balancing heat evolution against heat extraction: q = hΔT = vΔH_F i.e., v = hΔT/ΔH_F where q is the heat flux and ΔH_F is latent heat released on solidification.

> Chill casting uses a massive metal mould with a large thermal capacity or a water cooled metal mould so that Bi ≪ 1.

> For small Bi the thermal resistance of the interface dominates that of the casting, which therefore remains at approximately a constant temperature. This is called Newtonian cooling.

URL: https://www.phase-trans.msm.cam.ac.uk/abstracts/L3-5.pdf

(my check) Integrating v over a slab of thickness V/A, with ΔH_F per unit volume = ρL, gives t = ρ L (V/A)/(h (T_m − T_0)). The quote does not contain this integrated form.

MIT 2.008 casting slides (text only, equations garbled): "Sand casting ts ~ (V/A)2 ... Die casting ts ~ (V/A)1". URL: https://web.mit.edu/2.008/www/lectures/2.008_13Casting_05S_print.pdf

### A4. Sand-mould properties and interfacial heat transfer coefficients

**Silica sand (green/virgin and reused, AlSi9Cu1Mg sand casting, MDPI *Machines* 2024, 12(6), 414; values identified by inverse fit to thermocouples)**

Quote:
> "The first optimisation phase determined the density as 1570 kg/m3 for virgin sand and 1560 kg/m3 for reused sand" ... "the standard value of 1520 kg/m3 from the Magmasoft database"

Table 2 (as given, T in °C, value):

| Property | Virgin sand | Reused sand | Units |
|---|---|---|---|
| Thermal conductivity | 20: 0.6 / 500: 0.5 / 800: 0.5 | 20: 0.4 / 500: 0.85 / 800: 0.85 | W/(m·K) |
| Specific heat | 20: 750 / 580: 1250 / 800: 1250 | 20: 840 / 580: 945 / 800: 945 | J/(kg·K) |
| Density | 1570 | 1560 | kg/m³ |
| HTC alloy–sand | 20: 830 / 479: 830 / 578: 1160 / 800: 1160 | 20: 770 / 479: 770 / 578: 1280 / 800: 1280 | W/(m²·K) |

Also quoted: "The HTC was also set constant at 800 W/m2K between the two sand moulds" and "3500 W/m2K between the steel frames."

URL: https://www.mdpi.com/2075-1702/12/6/414

**Green sand, measured (Krajewski et al. 2014, see A5)**
> the coefficient of thermal conductivity takes value from the range 1.6-0.7 W/(mK) during the first period of the mould heating by the solidifying casting. [...] Then its value stabilizes and linearly decreases to about 0.55 W/(mK).

Measured sand-mould density: 1 372 kg/m³ (Table 1). URL: as in A5.

**HTC ranges (Cambridge lecture notes)**
> Values of the heat transfer coefficient vary widely: 10 → 10² for large air gap; 10³ → 10⁴ for normal castings with gravity contact; 10⁵ → 10⁶ for excellent contact as in pressure casting.

URL: https://www.phase-trans.msm.cam.ac.uk/abstracts/L3-5.pdf (units are W m⁻² K⁻¹. The text does not print them, but h is defined through q = hΔT.)

**Permanent mould (H11 die steel, Al-7Si-0.3Mg; Hamasaiid et al., Metall. Mater. Trans. A 38 (2007) 1303, HAL open copy)**
> The maximum value is over 2.8 kWm–2 K–1 and then it decreases to 1 kWm–2 K–1 during the first fall. Twenty seconds later a second peak is observed to reach about 1.8 kWm–2 K–1. After the second peak, the final fall occurs toward zero, probably due to the formation of an air gap

> for the cycles performed with the white coating, q decreases from 1.15 MWm–2 to about 0.65 MWm–2 and the HTC decreases from about 4 kWm–2 K–1 to 2.4 kWm–2 K–1, while the coating thickness changes from 5 µm to 120 µm.

URL: https://hal.archives-ouvertes.fr/hal-00401082/file/Effect_of_mold_coating_materials_and_thickness_on_heat.pdf

| Interface | h | Units |
|---|---|---|
| Al alloy / silica sand (fit) | 770–1280 | W/m²K |
| Normal gravity casting (range) | 10³–10⁴ | W/m²K |
| Al-7Si-0.3Mg / coated H11 die, peak | 2.4–4 k (coating 120→5 µm) | W/m²K |
| same, after first fall | ~1 k, falling toward 0 with air gap | W/m²K |
| Pressure casting | 10⁵–10⁶ | W/m²K |

### A5. Published casting solidification benchmark (open access)

**Krajewski, Piwowarski, Żak, Krajewski, "Experiment and numerical modelling the time of plate-shape casting solidification vs. thermal conductivity of mould material", Archives of Metallurgy and Materials 59 (2014) 1405-1408, DOI 10.2478/amm-2014-0238**

Quote:
> In this experiment pure Al plate was cast into wet green-sand mould. During the experiment temperature field of the mould as well as cooling curve of the solidifying casting were registered.

> The time of solidification from the experiment is 186 s while by Nova Flow & Solid it is 260 s for the sand thermal conductivity λM = 0.5 W/(mK) and 230 s for the sand thermal conductivity λM = 0.6 W/(mK).

URL: https://journals.pan.pl//Content/89162/PDF/10172%20Volume%2059%20Issue%204-24%20paper.pdf.pdf

Table 1 (as printed):

| Property | Value | Units |
|---|---|---|
| Plate casting dimensions | 160 × 160 × 15,8 | mm |
| Liquid density ρ_LC | 2 400 | kg/m³ |
| Solid density ρ_SC | 2 660 | kg/m³ |
| Heat capacity, crystallization range | 960 – 1 170 | J/(kg·K) |
| Heat capacity, liquid | 1 086 | J/(kg·K) |
| Latent heat L_C | 398 000 | J/kg |
| Melt overheating ΔT_OH | 40 | K |
| Measured crystallization temperature | 656,27 | °C |
| Liquid thermal conductivity | 100 | W/(m·K) |
| Solid thermal conductivity | 125 – 165 | W/(m·K) |
| Sand mould density (measured) | 1 372 | kg/m³ |
| Initial mould temperature | 32 | °C |
| **Measured solidification time** | **186** | s |

Table 2, simulated τ_sol (Nova Flow & Solid) against the mean mould λ_M (experiment 186.0 s):

| λ_M (W/m·K) | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|
| τ_sol (s) | 260.2 | 228.9 | 202.3 | 180.3 | 162.7 |
| Error (%) | 39.9 | 23.1 | 8.8 | -3.1 | -12.5 |

Note: the abstract gives the purity as 99,95 % and the Table 1 heading as 99.5 %. The sand cp is not tabulated, and the mould diffusivity comes from an erf fit (their eq. 5). The cooling curves are figures only.

Re-read 2026-12-14 (PDF text layer, same URL) for the C5 set-up:
> The analysed variable parameter in numerical calculations was mould thermal conductivity of ﬁxed value taken from the range 0.5-0.9 W/(mK). Other mould parameters (initial temperature, mass density, heat capacity) and thermo-physical properties of liquid and solid casting were taken invariable.

> The measured time of solidiﬁcation was confronted with the one calculated from the analytical formula (1), [24,25]: √τSOL = √π MC / (2 FC bM (TCRYST − TAmb)) (LC + Cliq_C ∆TOH) (1)
> MC and FC – mass and cooling surface of casting; bM – coeﬃcient of heat accumulation of mould material is given by the mould thermal conductivity λM, heat capacity CM and density ρM: bM = √(λM CM ρM) (2)

> Fig. 1. Scheme of measuring system. Thermocouples location: TC.C – centre of the casting

(Formula (1) is the text layer's linearisation; the fraction and the bracket are as printed in the PDF.) What the
paper does NOT give: the sand heat capacity C_M (it is "taken invariable" but its value is not printed), the a_M
obtained from eq. (5), the mould's outer size (Fig. 1 is a drawing without numbers in the text layer), any
casting-mould interface coefficient, the Nova Flow & Solid mesh. The program's C5 case therefore takes perfect contact,
40 mm of sand (2 sqrt(a_M t) is about 20 mm at 200 s), the solidification time at the plate centre (TC.C), and an
assumed C_M = 1000 J/(kg K) (the MDPI 2024 virgin-sand fit, A4, spans 750 at 20 °C to 1250 at 580 °C).

---

## B. Welding

### B1. Rosenthal solutions

**Thick plate: moving point source on a semi-infinite body (Fereidouni and Van Hoa 2025, J. Thermoplastic Composite Materials 39(1) 140–171, PMC open copy, eq. 1, isotropic case)**

Quote:
> T = T_∞ + Q′/(2π k r) e^{−(U/(2γ))(r + x)}
> "where T∞ is the temperature at an infinite distance from the source," "Q′ is the heat power transferred to the semi-infinite solid," "k is thermal conductivity, γ is thermal diffusivity," "U is magnitude of the source velocity," "r is the absolute distance from the source," "and x is the distance from the source projected along the velocity vector"

URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC12707577/ (reconstructed from the page's math markup by the fetch tool)

**Thin plate: moving line source (Wikipedia "Moving heat source model for thin plates", wikitext)**

Quote:
> `P=\lim_{r \to 0}-{\partial\theta \over \partial r}2\pi r\lambda h` ... h : plate thickness.
> `\varphi=K_0\Bigl({Vr\over 2\kappa}\Bigl)` ... Substituting φ into the equation Rosenthal assumed for the solution of the original differential equation:
> `\theta=\theta_0+\Biggl(\frac{P}{2\pi\lambda h}\Biggr)e^{\Bigl(-\frac{Vw}{2\kappa}\Bigr)}K_0\Biggl(\frac{Vr}{2\kappa}\Biggr)`
> ... `w=x-Vt` ... `r=(w^2+y^2)^{1\over2}`

URL: https://en.wikipedia.org/wiki/Moving_heat_source_model_for_thin_plates (read via `...&action=raw`)

The same page also says:
> The assumption of a point, line, or plane heat source leads to inaccuracy in the vicinity of the fusion zone (where temperature is within about 20% of the melting temperature)

### B2. Goldak double ellipsoid and Gaussian surface flux

**Goldak double ellipsoid (Chiocca, Frendo, Bertini, Metals 2019, 9, 1142, eqs. 3-7)**

Quote:
> The double-ellipsoid heat source proposed by Goldak is based on the following set of equations: Q_s = ηUI, (3)
> q_f(x,y,z) = (6√3 f_f Q_s)/(a b C_f π√π) e^{−(3x²/C_f² + 3y²/a² + 3z²/b²)}, (4)
> q_r(x,y,z) = (6√3 f_r Q_s)/(a b C_r π√π) e^{−(3x²/C_r² + 3y²/a² + 3z²/b²)}, (5)
> f_f + f_r = 2, (6)  f_f = 2/(1 + C_r/C_f), f_r = 2/(1 + C_f/C_r), (7)
> where Q_s (W) is the heat distribution of the welding heat source, U (V) is the welding voltage and I (A) is the current of the welding process, while η is the efficiency of the process. In Equations (4) and (5), q_f and q_r (W m−3) are, respectively, the front and rear ellipsoidal heat distribution amount at point (x,y,z), while a, b, C_f and C_r are geometrical parameters of the ellipse.

(transcribed from the PDF text layer. Here x is the travel direction, C_f/C_r are the front/rear lengths, and a, b are the half-width and depth.)

URL: https://arpi.unipi.it/retrieve/e0d6c92e-54a2-fcf8-e053-d805fe0aa794/metals-09-01142-v2%20SALDATURE%20DISTR%20TERMICA.pdf

Their GMAW parameters (Table 1): 211 A, 25 V, 75 s welding time, 2.7 mm s⁻¹. Plate: S355JR, 190 mm square, 25 mm thick.

**Single ellipsoid (Goldak) as used for NeT TG1 (arXiv 1809.07663, eq. 29)**
> q(x,y,z) = 6√3 Q/(π√π r_x r_y r_z) e^{−3((x−x_c)/r_x)²} e^{−3((y−y_c)/r_y)²} e^{−3((z−z_c)/r_z)²}, (29)

(transcribed) URL: https://arxiv.org/pdf/1809.07663

**Gaussian surface source (Eagar–Tsai type, Wikipedia thin-plate page)**
> Following Rosenthal, researchers were able to approximate weld pool shape by assuming a Gaussian heat source defined by the equation: `Q(x,y)= {q\over 2\pi\sigma^2}e^{-{(x^2+y^2)\over2\sigma^2}}`

URL: https://en.wikipedia.org/wiki/Moving_heat_source_model_for_thin_plates

**Analytical transient solution for a moving Gaussian or ellipsoidal volume source (Eagar–Tsai 1983 / Nguyen et al. 1999):**
not found in a readable open source. arXiv 2404.08834 (Asghari Ilani and Banad) gives an analytical solution
for a single semi-ellipsoid only. I did not extract its equation.

### B3. NeT TG1 single bead on a 316L plate

**Geometry and heat input (from arXiv 1809.07663, which uses the NeT protocol)**

Quote:
> This benchmark problem is produced by the European Network on Neutron Techniques Standardization for Structural Integrity (NeT) [...] the plate has dimensions 180 mm × 120 mm × 17 mm in length, width and thickness, respectively. Additionally, the bead that is laid down on the top surface of the plate has a width of 5 mm, thickness of 0.8 mm and a length of 60 mm. According to the benchmark protocol, the plate and the bead material is AISI Type 316L stainless steel.

> The heat input from the welding torch, which travels with the speed of 2.27 mm/s, is defined by NeT as 633 J/mm. [...] rx, ry and rz are assumed to be 1.9 mm, 3.2 mm and 2.8 mm, respectively. Moreover, in equation (29) Q is the power of the heat source, which is computed from the heat input and the welding speed as 1437 Watt.

> The convection coefficient and the emissivity are taken as 10 W/m2K and 0.75, respectively [...] the ambient temperature is also assumed to be constant at 20 °C.

> the density and Poisson's ratio are assumed to be constant values of 7966 kg m−3 and 0.294, respectively and latent heat is taken as 260 kJ/kg. [...] Over the melting temperature of 1400 °C these values are assumed to be constant.

URL: https://arxiv.org/pdf/1809.07663

| Item | Value | Units |
|---|---|---|
| Plate L × W × t | 180 × 120 × 17 | mm |
| Bead length / width / height | 60 / 5 / 0.8 | mm |
| Travel speed | 2.27 | mm/s |
| Net heat input (NeT) | 633 | J/mm |
| Net power | 1437 | W |
| Ellipsoid semi-axes (Shan et al.) | 1.9 / 3.2 / 2.8 | mm |

**Review of the round robin (JRC91654 abstract; the full paper is Smith et al., IJPVP 120–121 (2014) 93–140)**
> "This paper reviews the European network NeT round-robin activities on measuring and simulating the residual stresses" ... "From 2002 to 2010, fourteen independent sets of residual stress measurements were made using five different techniques" ... "over forty finite element simulations were performed" ... "mixed isotropic-kinematic hardening being the most accurate for the AISI 316L plate material"

URL: https://publications.jrc.ec.europa.eu/repository/handle/JRC91654

**MEASURED numbers (peak longitudinal and transverse residual stress, distortion, thermocouple peaks) and arc efficiency:**
not found in a readable open source. Elsevier IJPVP is paywalled. oro.open.ac.uk/15035 (Bouchard 2009) and
core.ac.uk/download/96781502.pdf both returned 403. arXiv 1809.07663 compares against measurements only in
plots (Figs. 21–22).

---

## C. Additive manufacturing

### C1. NIST AM-Bench 2018, AMB2018-01 bridge structures (L-PBF, IN625 and 15-5PH)

**Geometry and build (Heigel, Lane, Levine, Phan, Whiting, J. Res. NIST 125, 125005 (2020))**

Quote:
> Figure 4 presents a schematic of the part that is 75 mm long, 12 mm tall, and 5 mm wide, with 7 mm tall 'legs' that form into 45° overhangs below a solid structure.

> The bottom half of the structure consists of 12 legs of varying size and a larger base. The top half of the structure consists of a single bridge section that connects the legs to the base

> The substrates used were 100 mm squares, 12.7 mm thick [...] The build was repeated twice in each material to produce eight total parts of each material.

> the contour scan of the large legs (L1, L4, L7, L10), which were 5 mm squares

Table 2: "Total number of layers 624", "Step change in build plate height between each layer 0.020 mm", "Contour scan speed 900 mm/s", "Contour laser power 100 W", "Infill scan speed 800 mm/s", "Infill laser power 195 W", "Distance between adjacent scan vectors 0.100 mm", "Spot size was based on vendor-supplied values 0.10 mm", "Inert gas Nitrogen"

URL: https://nvlpubs.nist.gov/nistpubs/jres/125/jres.125.005.pdf

**Measured deflection after leg separation (NIST challenge page CHAL-AMB2018-01-PD)**

Quote:
> Before any measurements are made, the tops of the 11 ridges are ground to provide smooth surfaces
> The 12 legs are then separated from the baseplate via electrical discharge machining (EDM).
> Part deflection is calculated by the difference between these two sets of measurements.
> The points on the plot are the averages of the deflection calculated from the 3 measurement points across each ridge.
> The IN625 part experiences a greater amount of deflection (1.276 mm at ridge 1) compared to the 15-5 part (1.168 mm at ridge 1).

URL: https://www.nist.gov/ambench/chal-amb2018-01-pd

| Part | Sample ID | Deflection at ridge 1 | Units |
|---|---|---|---|
| IN625 bridge | AMB2018-01-625-CBM-B1-P3 | 1.276 | mm |
| 15-5PH bridge | AMB2018-01-15.5-CBM-B3-P3 | 1.168 | mm |
| Overall part | 75 L × 12 H × 5 W, legs 7 tall | – | mm |

The ridge 2..11 values appear only in the page figure. Phan et al. 2019 (IMMI) was not read.

---

## D. Sheet forming

### D1. Pure bending of an elastic–perfectly plastic strip, and springback

**Closed form (Uzun and Korsunsky, Archive of Applied Mechanics (2026) 96:86, open access; rectangular section of half-height h, width 2b, elastic-core half-height h_e)**

Quote:
> M = (2Ebκh_e/3)(3h² − h_e²) (12b)
> M = (4Ebκ_r/3) h³ − (2Ebκ/3)(2h³ − 3h²h_e + h_e³) = 0 (14b)
> κ_r = κ (2h³ − 3h²h_e + h_e³)/(2h³) (15)
> δε(y) = (κ − κ_r) y = ... = (3h² − h_e²) ε_y y/(2h³) (16)
> "Equation 15 presents the final closed-form expression for the residual curvature as a function of the applied curvature, the beam half-height, h, and the elastic-core height, h_e"

(transcribed from the PDF text layer.) Elsewhere in the paper: "It is tied to the applied curvature through the yield condition at the boundary", i.e. h_e = ε_y/κ.

URL: https://ora.ox.ac.uk/objects/uuid:2aea8322-4e14-4cc3-a9dc-357a8c20c70c/files/rdr26z0716

(my check) Set h = t/2, h_e = σ_y R_i/E' (plane strain E' = E/(1−ν²)) and x = σ_y R_i/(E' t), so h_e/h = 2x.
Eq. 15 then becomes κ_r/κ = R_i/R_f = 1 − 3x + 4x³. This is the Gardiner form. The paper is for a beam
(E). Using E' for plane strain is the usual substitution and is not stated in this paper. The unloading
step in eq. 14 is the elastic Δκ = M/(EI) with I = (2b)(2h)³/12.

**Gardiner (1957) formula, quoted from an open source:** not found or not readable. MIT OCW 2.008
homework PDFs returned 404/HTML, the NYCU 1990 paper returned 404, and Machinery's Handbook (flippingbook)
was not used. Citation as listed in search results: F.J. Gardiner, "The Springback of Metals", Trans. ASME
79 (1957).

Linear hardening M(κ): not found in a readable open source (derived, F11).

**Plane-strain moduli of a wide sheet (added 2026-12-14 for the springback sub-type).** The closed form above is
for a beam (fibres in uniaxial stress). A strip of a wide sheet bends in plane strain (no strain across the width); the
two substitutions and their sources:

*Elastic: the bending stiffness of a plate per unit width.* Quote (Wikipedia, "Bending of plates", wikitext):
> "For a thin rectangular plate of thickness <math>H</math>, [[Young's modulus]] <math>E</math>,"
> "The [[flexural rigidity]] is given by"
> ":<math>D = \frac{EH^3}{12\left(1-\nu^2\right)}</math>"
> "Cylindrical bending occurs when a rectangular plate that has dimensions <math>a \times b \times h</math>," ...
> "Such a plate takes the shape of the surface of a cylinder."

URL: https://en.wikipedia.org/w/index.php?title=Bending_of_plates&action=raw (read 2026-12-14)

So per unit width M = D kappa = E' t^3 kappa / 12 with E' = E / (1 - nu^2): the beam's E I is replaced by E' t^3 / 12
(the elastic unloading of the springback, Uzun and Korsunsky eq. 14b with E -> E').

*Plastic: the yield stress in plane strain.* Quote (DoITPoMS, University of Cambridge, TLP "Metal forming 3", page
"Plane strain"):
> "one principal strain (say ε3) is zero so that δε3=0."
> (σ1 − σ2) = 2k = 2Y/√3   [the page's equation; Y = uniaxial yield stress, k = shear yield stress]
> [the Tresca and von Mises criteria] "have the same result expressed in terms of k."

URL: https://doitpoms.ac.uk/tlplib/metal-forming-3/plane_strain.php (read 2026-12-14)

With the stress through the thickness zero (free faces), the fibre along the strip yields at S = 2 sigma_y / sqrt 3 in
plane strain (von Mises). Uzun and Korsunsky's eq. 12b / 15 with E -> E' and sigma_y -> S give the closed form the
program calls `springback_exact.closed_form` (h_e = S R_i / E', x = R_i S / (E' t), R_i / R_f = 1 - 3x + 4x^3).
These two substitutions are the classical idealisation (the von Mises fibre reaches S only gradually - sigma_2 / sigma_1
goes from nu to 1/2 - and the strip is curved): F11 gives the exact answer without them, and bench S0 prints how far
the closed form is from it (0.08 % on the moment, 0.007 % on R_i / R_f for S1).

### D2. NUMISHEET'93 U-channel (2-D draw bending)

Quote (Kella and Mallick, J. Manuf. Mater. Process. 2022, 6, 152, open access):
> The blank size has the aerial dimensions of 320 mm × 35 mm. A blank length of 320 mm is used instead of 350 mm to match the blank length used in the springback experiments described later. [...] The blank is drawn to a depth of 70 mm

> The angular changes in the sidewall and the flange are measured by the wall angle θ1 and the flange angle θ2, respectively. The description of θ1 and θ2 along with the standard procedure given in Numisheet'93 is followed [...] the curvature of the wall of the formed U-channel, referred to as the sidewall curl, is measured by its radius ρ. The radius of curvature is measured by the radius of a curve fitted through three points A, B and C

> Numisheet'93 has 0.2 mm clearance.

URL: https://pdfs.semanticscholar.org/ab73/472842dfb8e6807c0d193df7046a97c8c0b9.pdf

Quote (Wagoner, "Sheet Springback", chapter 42, Fig. 42.1 caption):
> U-channel springback benchmark of NUMISHEET '93 (Makinouchi et al. 1993). Each point on the plot represents a simulation result while the error bars represent the approximate scatter of the experimental results.

URL: http://li.mit.edu/Stuff/RHW/Upload/50.pdf (the experimental averages appear only in the plot)

| Item | Value | Units | Source |
|---|---|---|---|
| Blank (original) | 350 × 35 | mm | Kella (says 350 replaced by 320) |
| Draw depth | 70 | mm | Kella (their model) |
| Punch–die clearance | 0.2 | mm | Kella |
| Measured θ1, θ2, ρ means (mild steel, HSS, Al) | not found | – | – |

The full tool geometry (punch width, radii) appears only in Kella Fig. 2a, which is an image. Kella used
5 mm and later 8 mm radii in their own tests.
**Experimental θ1/θ2/ρ means and the official material data: not found / not readable.** The Abaqus
example pages returned 410 and 403, and the NUMISHEET'93 proceedings are not online.

---

## E. Material data

**Pure aluminium (Wikipedia Template:Infobox aluminium, wikitext)**

Quote: `|density= 2.699 g/cm3 ... (at 20 °C)`, `|density gpcm3mp=2.375`, `|melting point K=933.47`, `|melting point C=660.32`, `|heat fusion=10.71`, `|heat capacity=24.20`, `|thermal conductivity=237`, `thermal expansion comment={{val|22.87|e=−6}}/K (at 20 °C)`, `|Young's modulus=70`

URL: https://en.wikipedia.org/wiki/Template:Infobox_aluminium (read via `...&action=raw`)

| Property | Value | Units |
|---|---|---|
| Density (20 °C) | 2699 | kg/m³ |
| Density (liquid, at m.p.) | 2375 | kg/m³ |
| Melting point | 933.47 (660.32 °C) | K |
| Heat of fusion | 10.71 kJ/mol → 397 kJ/kg (my conversion, M = 26.98 g/mol) | |
| Heat capacity | 24.20 J/(mol·K) → 897 J/(kg·K) (my conversion) | |
| Thermal conductivity | 237 | W/(m·K) |
| CTE (20 °C) | 22.87e-6 | 1/K |
| Young's modulus | 70 | GPa |

The A5 table also has a measured value for 99.95 % Al: L_C = 398 000 J/kg, which agrees.

**A356 (Al-7Si-0.3Mg)**

Quote (Roy and Maijer, arXiv 1507.06938, Table 1, from Hétu et al. 1998):
> Cp (J kg-1 °C−1) A356 898.7 + 0.4270T ; kc (W m-1 °C−1) 7146 + 4.150T ; α (°C−1) 2.260 × 10−7 + (2.39 × 10−8) T ... A constant density, ρ, of 2670 kg m−3 was assumed as the density of A356

URL: https://arxiv.org/pdf/1507.06938

Caution: "7146 + 4.150T" W/m°C is physically impossible for an Al alloy, so the text layer or the
original is probably mis-scaled. Do not use the k expression. The density of 2670 kg/m³ and the cp
expression are usable.
**A356 solidus, liquidus and latent heat:** not found in a readable open source. MakeItFrom returned 403,
TotalMateria requires registration, the NIST materialsdata PDF returned 404, and the Scribd datasheets
were not used.

**316L stainless steel (NeT TG1 property set, arXiv 1809.07663, Table 1 and Table 2, sourced from Shan et al. and NeT)**

Quote (20 °C row of Table 1): "Temperature [°C] Specific heat [kJ/kg/°C] Conductivity [W/m/°C] Thermal expansion [×10⁶ mm/mm/°C] Young's modulus [GPa] 20 0.492 14.12 14.56 195.6"; 1400 °C row: "1400 0.659 33.78 20.21 2.0"
Quote (Table 2, 23 °C row, true stress [MPa] at true plastic strain 0%, 0.2%, 1%, 2%, 5%, 10%, 20%, 30%, 40%): "23 210 238 292 325 393 494 648 775 880"
Constants: "density and Poisson's ratio are assumed to be constant values of 7966 kg m−3 and 0.294 [...] latent heat is taken as 260 kJ/kg", "melting temperature of 1400 °C"

URL: https://arxiv.org/pdf/1809.07663

| Property (316L, ~20 °C) | Value | Units |
|---|---|---|
| Density | 7966 | kg/m³ |
| Specific heat | 492 | J/(kg·K) |
| Thermal conductivity | 14.12 | W/(m·K) |
| CTE (mean, as tabulated) | 14.56e-6 | 1/K |
| Young's modulus | 195.6 | GPa |
| Poisson's ratio | 0.294 | – |
| True stress at 0 % / 0.2 % plastic strain (23 °C) | 210 / 238 | MPa |
| Latent heat | 260 | kJ/kg |
| Melting temperature (model) | 1400 | °C |

The full Table 1 (20–1400 °C) is in the source. The rows of Table 2 above 23 °C parse ambiguously in the
text layer, so they are not transcribed here.

---

## Not found / not readable

- **A2 exact similarity solution for mould + solid shell (finite metal k, perfect contact).** I found only the mould-controlled limit (Flemings eq. via arXiv 1005.2706) and the AGH superheat form. BUET Lec B02 refused the connection, MIT OCW 3.044 Lec09 returned 404, and the MIT 2.008 slides have garbled equations.
- **Wikipedia's superheat factor in B**, written [1 + (cΔT/L)²]. No open source confirms or refutes it against (1 + cΔT/L)².
- **B2 analytical transient solutions (Eagar–Tsai 1983, Nguyen et al. 1999 double ellipsoid).** These are paywalled. I did not find an open copy of the equations.
- **B3 NeT TG1 measured values** (peak σ_L, σ_T, distortion, thermocouple peaks, arc efficiency). IJPVP is paywalled. oro.open.ac.uk and core.ac.uk returned 403. The JRC record has the abstract only. ANSTO/MDPI (TG6) and KIT (TG-related turning) do not give TG1 numbers.
- **C1 Phan et al. 2019 IMMI.** Not read. The ridge-1 deflections come from the NIST page. The values for ridges 2–11 are in a figure only.
- **D1 Gardiner 1957 formula verbatim**, and linear-hardening M(κ). The MIT OCW 2.008 PDFs returned 404/HTML and the NYCU paper returned 404 (tried again 2026-12-14: hmewrk_05_sol.pdf, hmewrk_05_04.pdf, the 2003 h6sol.pdf and the resource page - all 404; the riejournal air-bending paper returned 403; the boostkit copy of R. Chandramouli's lecture had no text layer). Uzun and Korsunsky eq. 15 reduces to the same expression (my algebra, see D1); the linear-hardening M(κ) is derived in F11 (the bilinear fibre with the plane-strain moduli, as B4's S4 for the uniaxial fibre).
- **D2 NUMISHEET'93 experimental θ1/θ2/ρ means and the official material data.** The Abaqus example docs returned 410/403, Scribd was not used, and the proceedings are not online.
- **E: A356 solidus, liquidus and latent heat** from a readable open source (MakeItFrom 403, NIST materialsdata 404). The A356 conductivity expression in arXiv 1507.06938 is evidently mis-scaled.

---

## F. How the program uses the sources (derivations, my own algebra - checked numerically, not presented as sources)

F1. Two-phase Neumann (A1, arXiv 2608.15941 eq. 28): `exact.neumann_two_phase` solves the same transcendental
equation written with fluxes, rho L lam sqrt(a_s) = k_s (Tm - Tw) e^-lam^2 / (erf lam sqrt(pi a_s)) - k_l (Ti - Tm)
e^-(lam nu)^2 / (erfc(lam nu) sqrt(pi a_l)), nu = sqrt(a_s / a_l); dividing by rho L sqrt(a_s) / sqrt(pi) gives eq. 28
term by term (Ste_s = c_s (Tm - Tw) / L, Ste_l = c_l (Ti - Tm) / L). Equal solid / liquid densities (as eq. 28).

F2. Casting poured against a semi-infinite mould (A2: the exact mould + shell solution was not found online). The
three-region similarity solution used by `exact.mould_casting` follows from the Neumann ansatz in each region: mould
x < 0: T = T0 + (Tc - T0) erfc(-x / 2 sqrt(a_m t)); shell: T = Tc + (Tm - Tc) erf(x / 2 sqrt(a_s t)) / erf(lam); liquid as
F1. Heat-flux continuity at x = 0 gives e_m (Tc - T0) = e_s (Tm - Tc) / erf(lam) (e = sqrt(k rho c), the "b_M" of
Krajewski eq. 2), hence a constant contact temperature Tc; the Stefan condition at the front closes it. Limits checked:
e_m -> infinity gives F1 with Tw = T0; k_s -> infinity with no superheat gives Flemings' mould-controlled law (A2):
s = (2 / sqrt(pi)) (Tm - T0) e_m sqrt(t) / (rho L), i.e. Chvorinov's B = (pi / 4) [rho L / (dT e_m)]^2. With superheat
the program uses H = L + c_l dT_superheat (Krajewski eq. 1, A2). With a sand mould and superheat the similarity
solution does not exist (the liquid's flux exceeds what the mould takes at small times: no root) - the C4 benchmark
therefore uses Chvorinov only.

F3. Interface-controlled solidification (A3: Bhadeshia's v = h dT / dH_F for Bi << 1): integrating ds/dt = h (Tm - T0) /
(rho L) over the casting modulus V/A gives t2 = rho L (V/A) / (h (Tm - T0)); the superheat is removed first by Newtonian
cooling, t1 = rho c (V/A) / h ln((Tp - T0) / (Tm - T0)).

F4. Moving Gaussian (Goldak with c_f = c_r) source, exact transient (B2: the Nguyen 1999 / Eagar-Tsai papers were not
readable): every instantaneous Gaussian of variances sig_i^2 = c_i^2 / 6 (Goldak's exp(-3 x^2 / c^2), B2) released at t'
in an infinite body stays Gaussian with variances sig_i^2 + 2 alpha (t - t') (heat kernel); with the insulated surface
z = 0 through the source centre the half-ellipsoid of power Q is, by the image, the full ellipsoid of power 2 Q in
infinite space. T - T0 = int_0^t 2 Q / (rho c) prod_i G(x_i - x_s,i(t'), sig_i^2 + 2 alpha (t - t')) dt'. Through the
thickness of an insulated plate (b -> uniform) the z factor is 1 / d and the power Q. Checked against Rosenthal (B1):
a 0.05 mm source after 400 s of travel gives Rosenthal's point / line source within 0.2 % (bench W1 / W2 last line).

F5. Layer activation (C1 is the published part-scale case; the exact check is mine): a bar on [0, L] with insulated ends
holds T = sum a_n cos(n pi x / L) exp(-alpha (n pi / L)^2 t); at each layer the field on the longer bar (old field +
T_dep on the new layer) is expanded again (coefficients by quadrature on 4001 points, 400 modes). Energy balance: the
mean temperature after k layers is (L_{k-1} mean + d T_dep) / L_k exactly.

F6. Bar held at both ends, free sideways, uniform temperature change (thermo-plastic check M1 / A2): total axial strain
0 = sigma / E + alpha dT + eps_p (uniaxial stress), yield |sigma| = sy + H eps_bar; first yield at dT = sy / (E alpha);
`mech.uniaxial_constrained` integrates this 1-D model in 2000 sub-steps per segment (exact for piecewise-linear loading).
For elastic - perfectly plastic material (H = 0) heated beyond 2 sy / (E alpha) and cooled back, the residual stress is
+sy (tension).

F7. Not used as a pass/fail benchmark (no open numbers that fit a part-scale run on this PC): NeT TG1 residual stresses
(B3, paywalled), AM-Bench 2018 bridge deflection (C1: IN625 1.276 mm, 15-5PH 1.168 mm after EDM release - quoted above;
the part is 75 x 12 x 5 mm with 624 layers of 20 um, a run of hours with the layers lumped and the cut modelled, see the
README limits), NUMISHEET'93 springback angles (D2, not readable).

F8. Start temperature of a node shared by casting and mould (perfect contact, one conformal mesh; my reasoning,
checked numerically 2026-12-14). Both heat solvers lump capacity and latent heat at the nodes (vertex rule): a shared
node carries a quarter of every metal and every mould element around it. Giving it the mean of the pour and mould
temperatures (as before 2026-12-14) starts that node's share of the metal below the solidus: its latent heat and
superheat are gone at t = 0, an energy loss of order (element size) / (casting modulus). The node now starts at the
temperature T* where its lumped enthalpy holds exactly what the pieces bring: (C_m + C_s) T* + L_m f(T*) = C_m T_pour +
L_m f(T_pour) + C_s T_mould (C = lumped rho c V / 4 sums, L_m the lumped rho L, f the smooth liquid fraction; H is
increasing, bisection). Effect: 1-D Krajewski data, 3 mm elements 144 -> 182 s (0.5 mm elements 177 -> 182 s;
Chvorinov 180.6 s); C2 shell error +2.7 % -> -0.4 %; C4 -2.8 % -> +0.75 %; C5 3-D 70.1 s -> 128 s (6 / 9 / 12 mm:
see the README).

F9. The Goldak load (my reasoning). The Galerkin load of a volume source is f_i = int q phi_i dx. Until 2026-12-14
scikit-fem sampled q at the nodes (lumped: f_i = q(x_i) V_i) and FEniCSx integrated the P1 interpolant of q; both
converge to f_i as h -> 0, but differ by O(h^2 / sigma^2) - large when the Goldak Gaussian sigma = c / sqrt 6 (B2:
exp(-3 x^2 / c^2) = exp(-x^2 / (2 sigma^2))) spans two elements. Both now integrate q itself with a degree-4 rule
(scikit-fem: LinearForm evaluating the NumPy Goldak at the quadrature points; DOLFINx: the Goldak density as a UFL
expression of the spatial coordinate) and scale the sum to Q. W4 mesh study in the README.

F10. Element birth in the thermo-plastic stage (my reasoning; checked by the exact case A4). A newly built element is
strain-free at the moment it joins (its total strain, thermal part included, and its temperature become its
references), and it is laid at its nominal place: nodes that no built element holds yet have zero displacement when
the element joins (the machine deposits each layer at its programmed height); nodes shared with the part keep the
part's displacement. CalculiX's *MODEL CHANGE, ADD (measured, A4 / A2): the reactivated element is strain-free with its
reference taken at the end of the first increment after the ADD - the program therefore adds elements in a step of
their own in which the temperature does not change. A4 exact answer: after the birth the bar is uniform and held at
both ends, so its stress is the uniaxial answer of F6 for 0 -> -800 K everywhere (266.53 MPa).

F11. Sheet-forming springback, the exact answer (my derivation; `springback_exact.py`, checked in bench S0). A strip of
a wide sheet in pure bending (plane strain, no load but the end moments) bends into a circular arc: the material line
at reference position X (along the strip) lies on the radius at angle kappa0 X (kappa0 = bend angle per unit
reference length), the fibre at reference depth zeta (from the inner face) at the radius r(zeta). Principal stretches:
lambda_t = kappa0 r along the strip, lambda_r = dr / dzeta through the thickness, 1 across the width - their directions
are fixed in the material, so the multiplicative J2 with Hencky strain and the exponential map (S2 of
docs/research_nl_plastic_large.md: what fenicsx_nl.py implements; CalculiX's *PLASTIC with NLGEOM differs only in its
hyperelastic law, second order in the elastic strain) reduces EXACTLY to the small-strain radial return in the
principal log strains (ln lambda_t, ln lambda_r, 0) with Kirchhoff stresses, yield on tau / J. Equilibrium: the virtual
work int (tau_t d ln lambda_t + tau_r d ln lambda_r) dzeta = 0 for every variation of r(zeta); its strong form is
d(r sigma_r)/dr = sigma_t with sigma_r = 0 on both faces (radial equilibrium of a curved strip), and it implies zero net
force int sigma_t dr = [r sigma_r] = 0. Moment per unit width M = int sigma_t r dr about the centre (any point: no net
force) = the generalised force of kappa0. Bending: kappa0 in `steps` equal increments, each fibre's return from its
committed state. Release: kappa0 free and M = 0 (the fibres unload elastically; the return map would catch reverse
yielding). Discretisation: linear elements in zeta for w = r - 1/kappa0 (well conditioned: no large numbers cancel),
one fibre at each element centre (the midpoint rule: a strip's fibre at the centre sees consistent lambda_t and
lambda_r - two Gauss points with a constant lambda_r per element gave O(h) radial-stress errors of 10-17 MPa, seen in
development), analytic consistent tangent (checked against finite differences to 1e-8), Newton (a fibre exactly on
the yield surface gets the elastic slope in the release: it unloads). Surface stresses: the two outermost fibres
extrapolated linearly. Convergence (S0): n 400 / 100 steps against n 800 / 200 steps 3e-6 (H 0) and 7e-6 (H 1500);
elastic limit M = E' t^3 kappa / 12 to 0.003 %. Against the closed form (S1 case: E 70 GPa, nu 0.3, sigma_y 150 MPa,
t 1 mm, R 25 mm): moment -0.076 %, R_i / R_f +0.007 %, mean of the two faces' residual stress -0.08 %; each face's
residual differs by +-3.1 MPa = the curved-beam (Winkler) effect +-t/(3R) of the unloading stress, which the
small-strain closed form leaves out.
Linear hardening closed form (the bilinear fibre in plane strain, my algebra as B4's S4): fibre sigma = E' eps up to
S, then S + Et' (eps - S/E') with the plane-strain plastic modulus P' = 4 H / 3 (sigma_1 = (2/sqrt3) sigma_eq and
eps_1p = (sqrt3/2) eps_eq,p in fully developed plane-strain flow) and 1 / Et' = 1 / E' + 1 / P'; elastic core c = S /
(E' kappa); M = 2 [E' kappa c^3 / 3 + (S - Et' S / E')(t^2 / 4 - c^2) / 2 + Et' kappa (t^3 / 8 - c^3) / 3] per unit width.

F12. Sheet-forming springback, the finite-element model (my reasoning). Half the strip (x from the middle to one end)
by symmetry; a slice of the width with u_y = 0 on both cut faces (plane strain - a strip of a wide sheet). End section:
held in the plane through its middle line with the normal turned by the half bend angle, free to slide in it and to
change its thickness: the uniform arc (F11) satisfies this exactly (every section of the arc is a radial plane), so the
3-D model's answer IS the uniform bend, with no end zone - a rigid end section instead would stop the end's fibres from
contracting in thickness, i.e. from yielding (estimated ~1 % on the end angle at L/t = 40, not used). Middle section:
one plane x = const that may move along x (the chord shortens) with u_z = 0 on its mid-thickness line (position only).
Release: the end condition removed, the middle plane held where it is. FEniCSx eliminates the constraints (rotated
nodal bases at the end, master-slave on the middle plane) and spreads each increment's turn of the end plane through
the strip with the converged tangent (lifting); CalculiX uses a PLANE *MPC through three auxiliary nodes turned by
*AMPLITUDE tables, *EQUATIONs for the middle plane and *EQUATION, REMOVE for the release (CalculiX manual, *MPC and
*EQUATION: https://web.mit.edu/calculix_v2.7/CalculiX/ccx_2.7/doc/ccx/node220.html, .../node200.html). Outputs: the
moment from the end plane's reactions (CalculiX: the auxiliary nodes' RF), the bend radius as the length of the
deformed mid-thickness line over its angle (R = s / theta, under load and after release: R_i / R_f), the angle after
release from a plane fitted through the end section's nodes, the stress along the strip (rotated to the local
direction of the arc) at the outer / inner faces averaged over the half of the strip next to the middle. The study's
verdict compares the two solvers; after a bend that hardly yields the angle after release, R_i / R_f and the residual
stresses are near zero and are judged on the springback angle, 1 - R_i / R_f and a tenth of the yield stress (bench
S3).

### D3. Air bending with a die: measured angles (found 2026-12-16; not yet used)

Source: Mandic, Delic, Adamovic, Arsic, Ratkovic, Ivkovic, Ilic, "An Experimental-Numerical Framework for Springback
Prediction and Angle Compensation in Air Bending with Additively Manufactured Polymer Tools", J. Manuf. Mater. Process.
2026, 10, 30, https://doi.org/10.3390/jmmp10010030 (read as PDF from scidar.kg.ac.rs; figures looked at).

| quantity | value | where |
|---|---|---|
| sheet | DC04, 35 x 60 mm, t 0.8 mm | 2.3.1 |
| Rp 0 / 45 / 90 deg | 151 / 158 / 153 MPa | Table 1 |
| Rm | 301 / 311 / 290 MPa | Table 1 |
| flow curve | 542.66 phi^0.2259 MPa (R2 0.996) | eq. 1 |
| anisotropy used in their model | r = 1.54 (Hill) | 2.4 |
| metal tools | punch radius 3.2 mm, 89 deg; die radius 4 mm, 90 deg | 3.1.1 |
| friction in their model | 0.1 (a library value, not measured) | 2.4 |

| load (N) | angle after release, scanner | goniometer | their model |
|---|---|---|---|
| 600 | 95.89 | 96 | 96.33 |
| 1000 | 93.64 | 93.5 | 94.66 |
| 1500 | 93.18 | 93.2 | 94.42 |
| 2000 | 92.51 | 92.5 | 93.46 |

Force - stroke (Fig. 11, read from the graph): a plateau of about 550-600 N, then a steep rise at a stroke of 4.9 mm.
**Missing: the die opening, E and nu, repeats / scatter. CONTRADICTION (DERIVED):** Fig. 17 (dies of the later
compensation study, 84-86 deg) draws a V 7.9 mm deep with a 4 mm root. For a 90 deg V that is an opening of about
19.1 mm and the punch bottoms at a stroke of 7.9 mm, not 4.9. A stroke of 4.9 mm fits an opening of about 13.1 mm. So
the opening has to be inferred from the stroke; the angles and the plateau force are then still independent checks, but
a comparison must say so and must not be called a clean validation.

Others: U. Porto UCB test (DP780, HSLA420, AA5754, 10.24840/2183-6493_010-001_001279): the site refuses automated
downloads (403), not read. Doungmarda and Thipprakmas, Metals 2023, 13, 587: V-die forces; angles only in a graph.
Yaman and Tekiner (AISI 1030, 10.21278/TOF.503085425) and Stachowicz 2003: text extracted, not yet evaluated.

## C5 casting: where the -29 % came from (2026-12-21)

The PDF of the 2014 paper was read again, figures included. **The program was not at fault; the benchmark's sand data were.**
* The 0.7 W/m K used until now is one row of the paper's parameter sweep (Table 2), not a measured value. The conductivity
  measured on this sand is Fig. 4: "the coefficient of thermal conductivity takes value from the range 1.6-0.7 W/(mK)
  during the first period of the mould heating ... Then its value stabilizes and linearly decreases to about 0.55 W/(mK)."
  Read off the figure: 0.63 at 110 degC, 0.585 at 130, 0.575 at 200, 0.56 at 300, 0.53 at 450 (where it ends).
* The specific heat is not printed. Quartz (NIST WebBook, Shomate equation of Chase 1998,
  https://webbook.nist.gov/cgi/cbook.cgi?ID=C14808607&Type=JANAFS&Plot=on) has a mean of 1052 J/kg K from 32 to 656 degC,
  so the assumed 1000 was close. Support: calorimetry of a quartz moulding sand, about 750 (room temperature) to 1025
  J/(kg K) at 300 degC (Piwowarski et al. 2026, Arch. Foundry Eng. 26(2) 106-112, doi 10.24425/afe.2026.157995).
* The study takes constant properties. The benchmark now computes the constant pair with the same heat uptake as the
  temperature-dependent sand (equivalent_b: heat accumulation 868 W s^0.5/m2 K; it was 980).
* Result, no value fitted: **162.1 s on both solvers against 186 s measured, -12.9 %** (limit 15 %, unchanged); the paper's
  formula (1) at the same data gives 160.5 s.
* Limits of this comparison: the paper derived its conductivity with a specific heat it does not print; the water's
  evaporation (shortens the time) and the casting-mould gap (lengthens it) are left out; the figure ends at 450 degC.

Second check, not scored: the 2026 paper's copper plate (150 x 150 x 15 mm, sand 1644.58 kg/m3, mean b 906.86, measured
solidification time 92 s). The same formula with their mean b gives 112 s with the density of copper near its melting
point (about 8350 kg/m3), i.e. +22 %. It misses in the OTHER direction, so there is no common bias. Their seven
thermocouples give conductivities from about 0.2 to 0.7 W/m K at 200 degC (read off Fig. 7), so the published mean is too
uncertain to judge a solver by; the pour temperature is not printed either. Sand castings of this kind test a solver to
about 15-25 %; the exact cases C1-C4 test it to about 1 %.
