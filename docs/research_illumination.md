# Illumination study (optical ray tracing): sourced constants and benchmark formulas

Researched 2026-12-10 for the new illumination study. Every number below was read on a page or PDF opened during this research and is quoted with its URL.

How to read
- "Quote" = verbatim text from the source. " | " separates adjacent table cells of the source; text in [square brackets] is mine. Glyphs that a PDF text layer dropped (ν, µ, ≥, ≤, ®, superscripts) were restored by looking at the rendered page.
- "(transcribed)" = the source prints the equation as an image or typeset maths; I copied it symbol by symbol from the rendered page.
- "(my calc)" = arithmetic on quoted inputs (Python, double precision). "(my algebra)" = a step that is not printed in the source.
- Vendor figures written "Ravg >x%", ">x" or "≥x" are lower limits, not typical means.
- No web archives, caches or changed user agents were used. No licensed standard (ISO, EN, DIN, IES, CIE) was downloaded, and none of the files opened carries a licensee name. Sites that refused a fetch are listed in section 6.

## 1. Refractive indices

### 1.1 SCHOTT N-BK7
Source: SCHOTT "Datasheet SCHOTT N-BK7® 517642.251", footer "As of 01-Dec-2023, subject to change", https://media.schott.com/api/public/content/41e799d0bf874807a0bb8e702fbb75b5
- n_d = 1.51680 at 587.6 nm. Quotes: "nd = 1.51680", "νd = 64.17", "ne = 1.51872"; Refractive Indices table rows "nd | 587.6 | 1.51680" and "ne | 546.1 | 1.51872".
- Sellmeier, section "Constants of Dispersion Formula": "B1 1.039612120", "B2 0.231792344", "B3 1.010469450", "C1 0.006000699", "C2 0.0200179144", "C3 103.56065300".
- Internal transmittance (for the non-absorbing assumption in 5d): row "546 | 0.998 | 0.996" under "l [nm] | ti [10mm] | ti [25mm]".

Formula, units and conditions: SCHOTT TIE-29 "Refractive Index and Dispersion", "Version August 2023", https://media.schott.com/api/public/content/aaa572afd854434fb7b3faa4bc46103f
- Eq. (10) (transcribed; the PDF text layer garbles it): n²(λ) − 1 = B1·λ²/(λ² − C1) + B2·λ²/(λ² − C2) + B3·λ²/(λ² − C3)
- "The wavelengths used in the equation have to be inserted in µm with the same number of digits as listed in Table 1. For practical purposes Equation (10) applies to refractive indices in air at room temperature. The achievable precision of this calculation is generally better than 1·10-5 in the visible spectral range." So C1..C3 are in µm² (my reading).
- "The dispersion equation is only valid within the spectral region in which refractive indices are listed in the data sheet of each glass."
- "The refractive index data given in the data sheets are measured relative to the refractive index measured in air." and "All data apply to room temperature and normal air pressure (0.10133 · 10^6 Pa)." Table 1 gives the d line as "587.5618" nm.
- Check (my calc): the data-sheet coefficients give n(0.5875618 µm) = 1.516800 and n(0.546074 µm) = 1.518722, matching the printed nd and ne.

Secondary check, refractiveindex.info database (the website served a bot-verification page; the same database's public GitHub file was read instead), https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/master/database/data/specs/schott/optical/N-BK7.yml : "SCHOTT Zemax catalog 2017-01-20b", "type: formula 2", "wavelength_range: 0.3 2.5", "coefficients: 0 1.03961212 0.00600069867 0.231792344 0.0200179144 1.01046945 103.560653", "temperature: 293", "nd: 1.5168". Its C1 = 0.00600069867 is the unrounded form of the data sheet's "0.006000699"; both give n_d = 1.516800 (my calc).

### 1.2 Fused silica
Primary: Heraeus "Quartz Glass for Optics Data and Properties", code "HCA-PTN-OPT_7.1/E/12.2019", "The data given here is correct for December 2019 and is subject to change." Copy hosted by the distributor Vitrocom: https://www.vitrocom.com/wp-content/uploads/2025/02/Heraeus-Suprasil-Data-Sheet.pdf
- n_d = 1.4585 (Suprasil family) at 587.56 nm, 20 °C, 1 bar. Quotes: "Refractive index at 20°C and 1 bar", "The given values are interpolated from measured values. More accurate data available upon request." Table header "Wavelenght nm | Suprasil®-family | Suprasil® 3001/3002/300 | Infrasil® / HOQ®" [sic], row "(nd) | 587,56 | 1,4585 | 1,4588 | 1,4586".
- Sellmeier, "Dispersion constants (Sellmeier)", column "Suprasil®-family, Spectrosil®": "B1 4,73115591·10-1", "B2 6,31038719·10-1", "B3 9,06404498·10-1", "C1 1,29957170·10-2", "C2 4,12809220·10-3", "C3 9,87685322·10^1"; "Sellmeier Equation: n² - 1 = B1λ²/(λ² - C1) + B2λ²/(λ² - C2) + B3λ²/(λ² -C3)", "Wavelength λ in µm at 20°C". Check (my calc): n(0.58756 µm) = 1.458465.
- Abbe number: "νd = (nd - 1)/(nF - nC) | 67,8".

Secondary: Malitson 1965 via the refractiveindex.info database (GitHub file, same access note as 1.1), https://github.com/polyanskiy/refractiveindex.info-database/blob/master/database/data/main/SiO2/nk/Malitson.yml
- Quotes: reference "I. H. Malitson. Interspecimen comparison of the refractive index of fused silica. J. Opt. Soc. Am. 55, 1205-1208 (1965)"; "Fused silica, 20 °C"; "type: formula 1"; "wavelength_range: 0.21 6.7"; "coefficients: 0 0.6961663 0.0684043 0.4079426 0.1162414 0.8974794 9.896161"; "* Sellmeier formula is reported in Ref. 1 for the 0.21–3.71 μm wavelength range."
- "formula 1" squares the resonance terms: n² − 1 = C1 + C2·λ²/(λ² − C3²) + C4·λ²/(λ² − C5²) + … (transcribed from Polyanskiy, "Refractiveindex.info database of optical constants", Sci Data 11:94 (2024), https://pmc.ncbi.nlm.nih.gov/articles/PMC10796781/ ; the same paper: wavelength "always specified in micrometers"). So n² − 1 = 0.6961663λ²/(λ² − 0.0684043²) + 0.4079426λ²/(λ² − 0.1162414²) + 0.8974794λ²/(λ² − 9.896161²). Check (my calc): n(0.5875618 µm) = 1.458464.
- Disagreement: Heraeus gives 1.4588 for Suprasil 3001/3002/300 and 1.4586 for Infrasil/HOQ (0.0003 above the Suprasil family). Corning HPFS 7980 could not be read (section 6).

### 1.3 PMMA (acrylic)
Primary: PLEXIGLAS® GS/XT technical information, "PLEXIGLAS® | Ref. No. 211-1 | 04/25", publisher POLYVANTIS GmbH (brand owner Röhm GmbH), https://www.plexiglas.de/files/plexiglas-content/pdf/technische-informationen/211-1-EN-PLEXIGLAS-GS-XT.pdf
- n = 1.491. Quote, columns "PLEXIGLAS® GS 0F00; 0Z09 | PLEXIGLAS® XT 0A000; 0A070 | PLEXIGLAS® Resist 45; 65; 75; 100 | Unit | Test standard": "Refractive index nD20 | 1.491 | 1.491 | 1.491 | - | ISO 489". Condition: sodium D line, 20 °C (nD20). Table heading "Typical property values (at 23°C and 50% relative humidity)".
- Same table, for the plate check in 5d: "Transmittance D65 | ~ 92 | ~ 92 | ~ 91 | % | DIN 5036, Part 3", "Reflecion loss the visible range (for each surface) | 4 | 4 | 4 | %" [sic], "Adsorption in the visible range | < 0.05 | < 0.05 | < 0.05 | %" [sic].

Second source: N. Sultanova, S. Kasarova, I. Nikolov, "Dispersion Properties of Optical Polymers", Acta Physica Polonica A 116, 585 (2009), https://przyrbwn.icm.edu.pl/APP/PDF/116/a116z442.pdf
- Table "Measured refractive indices and Abbe numbers of optical polymers", columns "436.8 | 486.1 | 587.6 | 632.8 | 703 | 833 | 879 | 1052 | νd | ν879": "PMMA | 1.502 | 1.497 | 1.491 | 1.489 | 1.486 | 1.484 | 1.483 | 1.481 | 59.2 | 96.7". So n_d = 1.491 at 587.6 nm.
- Conditions: "The measuring temperature was maintained at 20 °C by a thermostat" and "our measurements of OPs indices guarantee the accuracy of ±0.001."
- The two sources agree (1.491).

### 1.4 Polycarbonate
- Sultanova et al. 2009 (same URL and conditions as 1.3): "PC | 1.612 | 1.599 | 1.585 | 1.580 | 1.575 | 1.569 | 1.568 | 1.565 | 29.1 | 54.6". n_d = 1.585 at 587.6 nm, 20 °C, ±0.001.
- SABIC LEXAN™ OQ4320 (optical-quality PC resin), data reproduced by the distributor Shanghai Susheng, https://sushengpolymer.com/media/pdf/KIZd3d_LEXAN-OQ4320-resin.pdf : "LEXAN OQ4320 is a medium viscosity grade with a UV cut-off up to 400 nm and a greater optical purity than standard grades."; "Refractive Index | 1.586 | | ISO 489"; "Transmittance (2540 µm) | 88.0 to 90.0 | % | ASTM D1003"; "Haze (2540 µm) | < 0.80 | % | ASTM D1003". The sheet states no wavelength or temperature. Weak provenance: the PDF says "The information and data on this page are provided by manufacturers and document providers. SHANGHAI SUSHENG assumes no legal liability."
- Disagreement: 1.585 (measured, 587.6 nm) vs 1.586 (resin sheet, ISO 489). Covestro Makrolon pages could not be read (section 6).

### 1.5 Soda-lime / crown window glass
- Float glass: Pilkington North America "Technical Bulletin ATS-129 04/2025, PROPERTIES OF SODA-LIME SILICA FLOAT GLASS", https://www.pilkington.com/-/media/pilkington/site-content/usa/window-manufacturers/technical-bulletins/ats-129---properties-of-soda-lime-silica-float-glass.pdf : "Index of Refraction: (0.5893 µm, Sodium D Line) 1.523 | (1 µm) 1.511 | (2 µm) 1.499". n_D = 1.523 at 589.3 nm.
- SCHOTT B 270® ("highly transparent, super-white modified soda-lime glass"; "The crown glass B 270®"), data sheet "ENGLISH 06/2022", https://media.schott.com/api/public/content/bd52af0b4b4e4fe7b73817a5c92eb71c : "Refractive index ne | 1.5251 ± 0.001"; "Abbe value νe | 58.3 ± 0.6"; "Luminous transmittance at thickness in mm | τv D65 in %": "0.9 | 91.9", "2.0 | 91.7", "6.0 | 91.6". This is n_e at 546.07 nm; the sheet gives no n_d.
- B 270 n_d is NOT CONFIRMED. My estimate: n_d ≈ 1.5230, from n_e and ν_e using N-BK7's partial dispersion as a proxy (N-BK7 data sheet "Pe,d 0.2386", "nF - nC = 0.008054", "nF' - nC' = 0.008110"). SCHOTT's B 270 web page could not be opened (section 6).

### 1.6 Optical silicone for LED lenses
- Dow SILASTIC™ MS-1002 Moldable Silicone, Technical Data Sheet "Form No. 11-3312-01 F", "© 2019 The Dow Chemical Company", copy hosted by Protolabs: https://www.protolabs.com/media/hkybuiea/11-3312-01-silastic-ms-1002-moldable-silicone-1.pdf (Dow's own document link https://www.dow.com/documents/11/11-3312-01-silastic-ms-1002-moldable-silicone.pdf carries the same number in its file name but opened as a viewer page without the sheet text).
- Quotes: "Refractive Index at 632.8 nm | 1.41"; "Transmission at 380 nm, 3.2 mm | % | 89", "450 nm, 3.2 mm | % | 91", "760 nm, 3.2 mm | % | 94"; "Composition • Polydimethylsiloxane"; "Applications • Injection or compression molding for primary or secondary lenses, light pipes, light guides and other optic devices"; "Specification Writers: These values are not intended for use in preparing specifications."
- Dow product page https://www.dow.com/en-us/pdp.silastic-ms-1002-moldable-silicone-ab-kit.04093229z.html : "Luminous Transmittance (10 mm thickness) 90 %" (no refractive index shown there).
- Condition: n = 1.41 is at 632.8 nm, not the d line. No d-line value was found.

## 2. Specular mirror reflectance

### 2.1 Edmund Optics metallic coatings
Source: Edmund Optics application note "Metallic Mirror Coatings", Table 1 "Metallic Mirror Coating Summary", columns "Coating | Wavelength Range | Reflection Specification | Typical Energy Density Limit", https://www.edmundoptics.eu/knowledge-center/application-notes/optics/metallic-mirror-coatings/ (edmundoptics.com returned 403; the .eu site served the same note). Page note: "All graphs and values are typical and for reference only." No angle of incidence is stated for the metallic coatings.
- Protected aluminium: "Protected Aluminum | 400-700nm | Ravg >85% | 0.3 J/cm2 @ 532nm & 1064nm, 10ns" and "400-2000nm | Ravg >90%".
- Enhanced aluminium: "Enhanced Aluminum | 450-650nm | Ravg >95% | 0.2 J/cm2 @ 532nm, 10ns".
- Protected silver: "Protected Silver | 450-800nm | Ravg >98% | 0.5 J/cm2 @ 532nm & 1064nm, 10ns" and "2000-10000nm | Ravg >98.5%".
- Thorlabs: no value. thorlabs.com returned a page containing only the word "Thorlabs" for three different URLs (section 6).

### 2.2 Alanod MIRO lighting-reflector sheet
"Total light reflection" includes the diffuse part listed beside it; both rows cite "DIN 5036-3 (U-Globe) (8°)" (U-Globe = Ulbricht integrating sphere, 8° incidence: my reading; the standard itself was not opened).
- MIRO® 4 - High Specular (4400GP), product data sheet "4700/0058/004/12.25", https://alanod.com/_Resources/Persistent/8/a/5/1/8a5140fb5d9697e5c9f5c19cf7f839690042b267/MIRO%204-EN.pdf : "Diffuse light reflection | [%] | <12 | DIN 5036-3 (U-Globe) (8°)"; "Total light reflection | [%] | >94 | DIN 5036-3 (U-Globe) (8°)"; "The optical properties advised above are based on material thicknesses from 0,40 to 0,50 mm".
- MIRO-SILVER® 4 High Specular (4400AG), "4700/0057/001/08.13", https://alanod.com/_Resources/Persistent/e/f/1/c/ef1cc48d89ab28493ddd254fb3656f6939732296/MIRO-SILVER%204-EN.pdf : "Total light reflection | [%] | ≥ 98 | DIN 5036-3 (U-Globe) (8°)"; "Diffuse light reflection | [%] | ≤ 12 | DIN 5036-3 (U-Globe) (8°)"; "Reflectance class | A+ | DIN EN 16268".
- For a specular-only model the specular part is total − diffuse: MIRO 4 > 82 % (my calc, lower bound from >94 and <12). The sheets give no specular value directly.

## 3. Diffuse (matte, Lambertian-like) reflectance

### 3.1 Labsphere Spectralon
- Labsphere "Spectralon® Diffuse Reflectance Material" tech guide, "© 2023 Labsphere, Inc." "PB-14117-000 Rev 01", https://www.labsphere.com/wp-content/uploads/2023/01/Spectralon-Diffuse-Reflectance-Material-Tech-Guide.pdf : "Spectralon SRM-99 material gives the highest diffuse reflectance of any known material or coating over the UV-VIS-NIR region of the spectrum. The reflectance is generally >99% over a range from 400 to 1500 nm and >95% from 250 to 2500 nm." and "The material is also highly lambertian at wavelengths from 0.257 µm to 10.6 µm".
- Labsphere "Reflectance Coatings and Materials" technical guide, "© 2024 Labsphere, Inc." "PB-14117-000 Rev 04", https://www.labsphere.com/wp-content/uploads/2024/05/ReflectanceCoatingsMaterialsTechGuideRev04.pdf : "from 360 - 740 nm (VIS) the variance in reflectance is <0.5%"; table "Typical 8/H Reflectance Factors of Spectralon", 99 % grade: "400 | 0.98", "450 | 0.99" … "700 | 0.99".
- Disagreement (same vendor): text ">99%" from 400 nm vs table 0.98 at 400 nm.

### 3.2 Barium sulfate coating (Labsphere Spectraflect)
- Rev 04 guide (URL above): "Spectraflect is a specially formulated barium sulfate coating which produces a nearly perfect diffuse reflectance surface." "At thicknesses above 0.4 mm (0.016 inches), the coating is opaque with reflectance of >98% over the wavelength range from 400 to 1100 nm." Box "Typical 8/H Reflectance Factors of Spectraflect": "Reflectivity: @ 600 nm 96 - 98%". Table "Typical Reflectance Data of Labsphere Reflectance Coatings and Materials", Spectraflect column: "400 | … | 0.98", "500 | … | 0.98", "600 | … | 0.98", "700 | … | 0.97".
- Older data sheet "Spectraflect® 97% Diffuse Reflectance Coating", "© 2019 Labsphere" "PB-13026-000 Rev 01", https://labsphere.com/support/datasheets-library/spectraflect-datasheet/ : "At thicknesses above 0.5 mm (0.020 inches), the coating is opaque with reflectance of >96% over the wavelength range from 400 to 1000 nm."; "Reflectivity: @600 nm 97 - 98%"; "Typical Minimum Reflectance Values": "700 96.8", "600 97.2", "500 97.4", "400 97.1".
- Disagreement: >98 % (2024, >0.4 mm) vs >96 % (2019, >0.5 mm); both put 600 nm at 96-98 %.

### 3.3 Matte white paint (LRV)
- Sherwin-Williams "Premium Ceiling Paint, Interior Acrylic Latex Flat", "A27W00600/A27WQ0600 White", product data sheet dated "10/2023", https://www.sherwin-williams.com/document/PDS/en/035777983133/ (linked from https://www.sherwin-williams.com/homeowners/products/premium-ceiling-paint): "Color: White"; "Light Reflectance Value 92"; "Finish: 0-2 units @ 85°"; "This finish dries to an extremely flat finish."
- Benjamin Moore "Chantilly Lace OC-65" (a white colour, not a product), https://www.benjaminmoore.com/en-us/paint-colors/color/oc-65/chantilly-lace : "LRV 90.04".
- What LRV is, from a paint maker (Resene), https://www.resene.co.nz/homeown/problem-solver/light-reflectance-values-LRV.htm : "The approximate light reflectance value (LRV) of an individual colour indicates the proportion of light that a surface reflects compared to the amount of light that falls on that surface." and "Resene light reflectance values are measured from each colour standard using a spectrophotometer and are the CIE Tristimulus Y value (brightness) of the colour." So LRV/100 is a luminous (photopic) reflectance, not a spectral one (my reading). No source found states measurement geometry or how Lambertian a flat paint is.

## 4. Photometric units (BIPM)
Source: BIPM, "The International System of Units (SI)", "9th edition 2019", file version "V4.01 June 2026", https://www.bipm.org/documents/20126/41483022/SI-Brochure-9-EN.pdf (licensed CC BY 4.0, per the brochure).
- "Table 4. The 22 SI units with special names and symbols", columns "Derived quantity | Special name of unit | Symbol | Unit expressed in terms of base units (a) | Unit expressed in terms of other SI units" (p. 134):
  - "luminous flux | lumen | lm | cd sr (g) | cd sr"
  - "illuminance | lux | lx | cd sr m−2 | lm/m2"
  - note (g): "In photometry the name steradian and the symbol sr are usually retained in expressions for units."
  - note (c): "The steradian is the coherent unit for solid angle. One steradian is the solid angle subtended at the centre of a sphere by an area of the surface that is equal to the squared radius." … "An alternative definition is that a complete sphere subtends 4π sr about its centre."
- Candela (p. 131): "It is defined by taking the fixed numerical value of the luminous efficacy of monochromatic radiation of frequency 540 × 10^12 Hz, Kcd, to be 683 when expressed in the unit lm W−1, which is equal to cd sr W−1".

## 5. Benchmark formulas

### 5a. View (configuration) factors
J. R. Howell, "A Catalog of Radiation Heat Transfer Configuration Factors" (web 2nd edition, University of Texas at Austin). Equations are GIF images on the site (transcribed).
- Differential element to coaxial parallel disc: "B-12: Planar element dA1 to circular disk A2 in parallel plane. Normal to element passes through center of disk." "Definitions: H=h/r" (h = distance, r = disc radius, from the figure). F_d1-2 = 1/(H² + 1) = r²/(r² + h²). Reference cited: "Chung and Sumitra, 1972." http://www.thermalradiation.net/sectionb/B-12.html (equation image http://www.thermalradiation.net/images/B-12eq.gif)
- Disc to coaxial parallel disc: "Disk to parallel coaxial disk of unequal radius." "Definitions: R = r/a; X = 1 + (1 + R2²)/R1²" (a = separation, r1, r2 = radii, from the figure). F_1-2 = ½·{X − [X² − 4(R2/R1)²]^½}. References include "Hottel (1931)" and "Feingold (1978)". http://www.thermalradiation.net/sectionc/C-41.html (equation image http://www.thermalradiation.net/images/C-41eq_n.gif)
- Reciprocity, Introduction page, "The reciprocity relation is" dA1·F_d1-2 = A2·dF_2-d1 (Eq. 6); summation rule F_1-1 + F_1-2 + … + F_1-M = Σ F_1-m = 1 (Eq. 10). http://www.thermalradiation.net/intro.html
- Check values (my calc): B-12 with h = r gives 0.5; h = 2r gives 0.2. C-41 with r1 = r2 = a gives (3 − √5)/2 = 0.381966. C-41 with r1 = 0.5, r2 = 1, a = 1 gives F_1-2 = 0.468871 and F_2-1 = 0.117218, consistent with A1F12 = A2F21. C-41 with r1 → 0 tends to B-12.

### 5b. Solid angle of a rectangle
R. J. Mathar (Max-Planck Institute of Astronomy), "Solid Angle of a Rectangular Plate", "(Dated: February 21, 2014)", https://wiki.kern.phys.au.dk/mathar20051002.pdf
- Setup: "We consider a rectangular plate of size a × b (area ab) at a distance d to an observer. We consider only the special alignment where the vector normal of the plate surface starting at the plate center points to the observer".
- Result: "With the definition of two cone parameters α ≡ a/(2d) and β ≡ b/(2d), the previous equation yields the known result [5]" Ω(a, b, d) = 4 arccos √[(1 + α² + β²)/((1 + α²)(1 + β²))] (25) (transcribed). "The leading term Ω ≈ 4αβ = ab/d² is the ratio of the plate area over the squared distance."
- Off-axis, Appendix A, Eq. (A2) (transcribed): Ω = [Ω(2(A+a), 2(B+b), d) − Ω(2A, 2(B+b), d) − Ω(2(A+a), 2B, d) + Ω(2A, 2B, d)]/4, with A, B the offsets of the plate from the foot of the normal. With A = B = 0 (eye on the normal through a corner): Ω_corner(a, b, d) = Ω(2a, 2b, d)/4 (my algebra).
- Equivalent forms (my algebra, checked numerically to 1e-15): centre Ω = 4 arcsin[αβ/√((1+α²)(1+β²))] = 4 arctan[ab/(2d√(4d² + a² + b²))]; corner Ω = arctan[ab/(d√(a² + b² + d²))].
- Check values (my calc): a = b = 2d gives 2π/3 = 2.094395 sr (one face of a cube seen from its centre, a sixth of 4π sr: BIPM note (c)); a = 1, b = 2, d = 3: centre 0.208044 sr (ab/d² = 0.2222), corner 0.176324 sr.

### 5c. Fresnel reflectance
- Amplitude coefficients, I. Bazarov, Cornell "P3330 Exp Optics", lecture "Reflection and refraction", https://www.classe.cornell.edu/~ib38/teaching/p330/Lecture3.pdf (transcribed): slide 7 "S-polarization Fresnel ratios" r⊥ = (n_i cos θ_i − n_t cos θ_t)/(n_i cos θ_i + n_t cos θ_t); slide 8 "P-polarization Fresnel ratios" r∥ = (n_i cos θ_t − n_t cos θ_i)/(n_i cos θ_t + n_t cos θ_i). Slide 12: "R ≡ Reflected Power / Incident Power", R = r². Slide 13: "Note that R + T = 1".
- Normal incidence, same deck, slide 15 "Reflection at normal incidence" (transcribed): "When θi = 0," R = ((n_t − n_i)/(n_t + n_i))² "and" T = 4 n_t n_i/(n_t + n_i)²; "For an air-glass interface (ni = 1 and nt = 1.5), R = 4% and T = 96%"; "The values are the same, whichever direction the light travels, from air to glass or from glass to air."
- Second source for s/p and power reflectance: G. A. Smith, "Fresnel Equations", University of Arizona, https://webs.optics.arizona.edu/gsmith/Fresnel.html : rs = (n1 cos(θ1) − n2 cos(θ2))/(n1 cos(θ1) + n2 cos(θ2)), rp = (n2 cos(θ1) − n1 cos(θ2))/(n2 cos(θ1) + n1 cos(θ2)), "Rs = |rs|2", "Rp = |rp|2"; "Angles θ1 and θ2 represent the incident and transmitted angles relative to the surface normal." Its rp has the opposite sign to Cornell's r∥; Rp = |rp|² is the same.
- Unpolarized average: V. E. Alexopoulou et al., "A database of optical and thermal-radiative behaviour of materials under solar radiation", arXiv:2611.21281v1 (16 Nov 2026, preprint), https://arxiv.org/pdf/2611.21281 , Section 2.4: "The intensity reflectances are R_F,ω = |r_ω|² [19], with ω = s, p." "For unpolarized light, the single-interface reflectivity is the average" R_F = ½(R_F,s + R_F,p) (5) (transcribed). Snell's law, its Eq. (3): n1 sin θi = ñ sin θt.
- Check values (my calc), air to N-BK7 (n = 1.5168): normal R = 0.04216; 45°: Rs = 0.09598, Rp = 0.00921, R = 0.05260; Brewster angle 56.60° (Rp = 0).

### 5d. Non-absorbing plane-parallel plate, incoherent multiple reflections
- SCHOTT TIE-35 "Transmittance of optical glass", "Version November 2020", https://media.schott.com/api/public/content/110b56518128431b9f3134627d7f4c4e (transcribed): "With multiple reflections taken into account, the transmittance of the glass plate is:" τ = I/I0 = P·τi (1.3), with τi = Ii/Ii0 = internal transmittance (1.4), and P ≈ 2n/(n² + 1) (1.5). "P is called the "reflection factor" and has been derived from Fresnel's formula which describes the relation between the reflectivity r and the refractive index n. The used formulae for P is an approximation under the assumption that the absorption of optical glass is usually small in the relevant visible spectral range."
- arXiv:2611.21281 (URL above), Section 2.4.3 "Slab with incoherent internal reflections": "Sunlight is incoherent. The phase between multiply reflected beams is not maintained, so interference between internal reflections can be neglected." "For each polarization ω, slab transmissivity and reflectivity are [19]" T_r,ω = (1 − R_F,ω)² τ/(1 − R²_F,ω τ²), R_ω = R_F,ω + R_F,ω (1 − R_F,ω)² τ²/(1 − R²_F,ω τ²) (8) (transcribed), τ = single-pass internal transmittance (Eq. 7). "The unpolarized slab properties are the averages over s and p" (Eq. 9).
- With τ = 1: T = (1 − R)²/(1 − R²) = (1 − R)/(1 + R); with R = ((n − 1)/(n + 1))² this equals 2n/(n² + 1) exactly (my algebra), so TIE-35's P is exact for τi = 1 at normal incidence.
- Oblique incidence: apply the formula per polarization, then average (arXiv Eq. 8-9). Feeding the averaged R into (1 − R)/(1 + R) is wrong off normal: N-BK7 at 45° gives 0.90330 per-polarization vs 0.90007 (my calc); at 60°, 0.84421 vs 0.83157.
- Check values (my calc, normal incidence): N-BK7 0.91908; fused silica (1.4585) 0.93278; PMMA (1.491) 0.92520, R per surface 3.9 % (PLEXIGLAS sheet: "~ 92" and "4"); float glass (1.523) 0.91760; B 270 (n_e 1.5251) 0.91710 (SCHOTT measured τv D65 91.9 % at 0.9 mm); PC (1.585) 0.90256; MS-1002 (1.41) 0.94374.
- TIE-35 also says "Taking the refractive index range of optical glass from 1.4 to 2.1 the reflection factor P ranges from 0.92 to 0.75." Its own Eq. (1.5) gives 0.946 at n = 1.4 and 0.776 at n = 2.1 (my calc), so that sentence does not match the formula. Use the formula, not the sentence.

### 5e. Integrating sphere / closed diffuse enclosure
Labsphere technical guide "Integrating Sphere Theory and Applications", "© 2017 Labsphere, Inc.", https://labsphere.com/wp-content/uploads/2021/09/Integrating-Sphere-Theory-and-Applications.pdf , sections 1.2-1.2.2 (equations transcribed from the page images):
- Diffuse surface: L = Φ_i ρ/(π A) (EQ. 5); "Where ρ is the reflectance, A the illuminated area and π the total projected solid angle from the surface."
- Port fraction: "It is more convenient to write this term as (1-f) where f is the port fraction and f = (Ai + Ae)/As."
- After n reflections: Φ_i ρ(1 − f){1 + ρ(1 − f) + … + ρ^(n−1)(1 − f)^(n−1)} (EQ. 9). "Expanding to an infinite power series, and given that ρ(1-f) < 1, this reduces to a simpler form:" Φ_i ρ(1 − f)/(1 − ρ(1 − f)) (EQ. 10). "Equation 10 indicates that the total flux incident on the sphere surface is higher than the input flux due to multiple reflections inside the cavity."
- Wall radiance: L_s = Φ_i/(π A_s) · ρ/(1 − ρ(1 − f)) (EQ. 12). "The second part of the equation is a unitless quantity which can be referred to as the sphere multiplier." M = ρ/(1 − ρ(1 − f)) (EQ. 13). "A handy rule of thumb is that for most real integrating spheres (.94<ρ<.99 ; .02<f<.05), the sphere multiplier is in the range of 10 - 30."
- General form: M = ρ0/(1 − ρw(1 − Σf_i) − Σρ_i f_i) (EQ. 14) = ρ0/(1 − ρ̄) (EQ. 15). "The sphere multiplier in Eq. 13 is specific to the case where the incident flux impinges on the sphere wall, the wall reflectance is uniform and the reflectance of all port areas is zero."
- Relation to the brief's M = 1/(1 − ρ): Labsphere's M counts reflected flux only. Counting the first strike as well, the total flux reaching the wall is Φ_i + EQ. 10 = Φ_i/(1 − ρ(1 − f)), which is Φ_i/(1 − ρ) for a closed enclosure (f = 0) (my algebra). So 1/(1 − ρ) = 1 + M(f = 0). A closed-sphere benchmark: mean wall irradiance E = Φ/(A_s(1 − ρ)) including direct light; the reflected-only part Φρ/(A_s(1 − ρ)) (my algebra).
- Check values (my calc): ρ = 0.98, f = 0.02: M = 24.75 (inside Labsphere's 10-30). ρ = 0.98, f = 0: M = 49, 1/(1 − ρ) = 50. ρ = 0.90, f = 0: M = 9, 1/(1 − ρ) = 10.

### 5f. Illuminance on the axis of a Lambertian disc
- E. P. Hyde, "Geometrical theory of radiating surfaces with discussion of light tubes", Bulletin of the Bureau of Standards, Vol. 3, No. 1, pp. 81 ff., https://nvlpubs.nist.gov/nistpubs/bulletin/03/nbsbulletinv3n1p81_A2b.pdf . Definitions (p. 82): "J = intensity of illumination of the screen at P, i. e. the quantity of light per second falling normally on a unit area of the screen at P." "i = specific light intensity of the radiating element of surface dS, i. e. the quantity of light per second emitted normally by dS." (i is luminance in modern terms, my reading.) Setup (p. 87): "Suppose the plane to be a circle of radius a (Fig. 4). The illumination at P, of the screen normal to OP, where OP is perpendicular to the radiating circular disk at its center, O, is given by equation (1), integrated over the surface of the disk." Result (p. 88, transcribed): J = ∬ (i cos²θ/r²) dS = 2π i l² ∫₀ᵃ x dx/(x² + l²)² = π i a²/(a² + l²) (8), l = distance from the disc.
- So E = π L a²/(a² + d²) = π L sin²θ, where θ is the half-angle the disc subtends at the point, sin θ = a/√(a² + d²) (my algebra).
- Second route: Howell B-12 (5a) with reciprocity gives E = M_exit · F_d1-2 = M_exit · a²/(a² + d²), and for a Lambertian source "The exitance M of a Lambertian source or scene is related to its radiance L by π." "M = πL" (J. E. Greivenkamp, OPTI-502 "Radiative Transfer", slide 11-7, University of Arizona, https://wp.optics.arizona.edu/jgreivenkamp/wp-content/uploads/sites/11/2019/08/502-11-Radiative-Transfer.pdf). Both routes give the same E.
- Benchmark data, Hyde Table II "Deviation from the Inverse Square Law of the Radiation of a Flat Circular Disk of 10 mm radius" (relative to l = 1000 mm): "100 | 9.9020 × 10 | … | 1.0000 × 10² | … | − 0.98 %", "50 | 3.8465 × 10² | … | 4.0000 × 10² | … | − 3.8 %", "10 | 5.0005 × 10³ | … | 1.0000 × 10⁴ | … | −50.0 %". Eq. (8) reproduces every row to the printed digits (my calc) except l = 1 mm, where the table prints 9.9019 × 10³ and the formula gives 9.9020 × 10³.

## 6. Access problems and items not sourced
- Thorlabs (thorlabs.com group page objectgroup_id=139, product page PF10-03-P01, catalog page 773.pdf): each returned only the word "Thorlabs". No Thorlabs mirror value is used.
- Corning HPFS 7980 brochure (corning.com): HTTP 403. UQG Optics copies: bot-verification page. Dropped.
- Covestro Makrolon LED2245 product page (solutions.covestro.com): HTTP 403. Dropped. No Covestro refractive index is used. A search-engine snippet attributed 1.584 (ISO 489 Procedure A) to that page; it is NOT CONFIRMED and not used.
- SCHOTT B 270 "technical details" web page (schott.com, two locales): HTTP 429. The SCHOTT B 270 PDF (media.schott.com) was used instead; it gives n_e only.
- refractiveindex.info website: bot-verification page. Its public GitHub database files were read instead (1.1, 1.2).
- edmundoptics.com: HTTP 403; the same application note on edmundoptics.eu was used (2.1). RP Photonics (Fresnel page) and Newport/MKS (silver mirror page): HTTP 403, dropped.
- A K.D. Feddersen (distributor) Panlite brochure that was fetched while looking for a polycarbonate value had no refractive index and carries the line "This information is for internal use only."; nothing from it is used and the downloaded copy was deleted.
- NOT CONFIRMED: B 270 n_d (estimate 1.5230 only); MS-1002 at the d line; Thorlabs Ravg values; a measurement geometry or angular (Lambertian) behaviour for flat paint.

## 7. Summary: values for the app

| Quantity | Value used | Source |
|---|---|---|
| n_d, N-BK7 | 1.51680 (587.56 nm, in air, room temp.) | SCHOTT N-BK7 data sheet, 01-Dec-2023 |
| Sellmeier N-BK7 (λ in µm) | B1 1.039612120, B2 0.231792344, B3 1.010469450, C1 0.006000699, C2 0.0200179144, C3 103.56065300 µm² | SCHOTT N-BK7 data sheet; form and units: SCHOTT TIE-29 |
| n_d, fused silica | 1.4585 (587.56 nm, 20 °C, 1 bar) | Heraeus Quartz Glass for Optics, 12.2019 |
| Sellmeier fused silica (λ in µm) | Heraeus: B 0.473115591, 0.631038719, 0.906404498; C 0.0129957170, 0.00412809220, 98.7685322 µm² (alt.: Malitson, C squared) | Heraeus 12.2019; Malitson 1965 via refractiveindex.info database |
| n, PMMA | 1.491 (D line, 20 °C) | PLEXIGLAS 211-1 04/25; Sultanova 2009 (587.6 nm) |
| n, polycarbonate | 1.585 (587.6 nm, 20 °C); 1.586 (ISO 489) also published | Sultanova 2009; SABIC LEXAN OQ4320 (Susheng copy) |
| n, soda-lime float glass | 1.523 (589.3 nm) | Pilkington ATS-129, 04/2025 |
| n, SCHOTT B 270 | n_e 1.5251 ± 0.001 (546.07 nm) | SCHOTT B 270 data sheet, 06/2022 |
| n, optical silicone | 1.41 (632.8 nm) | Dow SILASTIC MS-1002 TDS 11-3312-01 F |
| R, protected Al | 0.85 (Ravg >85 %, 400-700 nm); 0.90 for 400-2000 nm | Edmund Optics, Metallic Mirror Coatings |
| R, enhanced Al | 0.95 (Ravg >95 %, 450-650 nm) | Edmund Optics |
| R, protected Ag | 0.98 (Ravg >98 %, 450-800 nm) | Edmund Optics |
| R total, MIRO 4 | 0.94 (>94 %, diffuse <12 %, DIN 5036-3, 8°) | Alanod 4700/0058/004/12.25 |
| R total, MIRO-SILVER 4 | 0.98 (≥98 %, diffuse ≤12 %) | Alanod 4700/0057/001/08.13 |
| ρ, Spectralon 99 % | 0.99 (>99 %, 400-1500 nm; table 0.98 at 400 nm) | Labsphere PB-14117-000 Rev 01 / Rev 04 |
| ρ, Spectraflect (BaSO4) | 0.98 (>98 %, 400-1100 nm, >0.4 mm); 2019 sheet: >96 %, 400-1000 nm | Labsphere Rev 04 (2024); PB-13026-000 Rev 01 (2019) |
| ρ, matte white paint | 0.92 (LRV 92, flat white); colour Chantilly Lace 0.90 (LRV 90.04) | Sherwin-Williams Premium Ceiling Paint PDS 10/2023; Benjamin Moore |
| LRV meaning | CIE tristimulus Y (luminous reflectance) × 100 | Resene |
| lux | lx = lm/m² = cd sr m⁻² | BIPM SI Brochure Table 4 |
| lumen | lm = cd sr | BIPM SI Brochure Table 4 |
| K_cd | 683 lm/W at 540 × 10¹² Hz | BIPM SI Brochure, candela definition |
| F, element to coaxial parallel disc | 1/(H² + 1), H = h/r | Howell B-12 |
| F, disc to coaxial parallel disc | ½{X − [X² − 4(R2/R1)²]^½}, X = 1 + (1 + R2²)/R1², R = r/a | Howell C-41 |
| Solid angle, rectangle, eye on centre normal | 4 arccos √[(1+α²+β²)/((1+α²)(1+β²))], α = a/2d, β = b/2d | Mathar 2014, Eq. 25 |
| Solid angle, eye on corner normal | Ω(2a, 2b, d)/4 = arctan[ab/(d√(a²+b²+d²))] | Mathar Eq. A2 (+ my algebra) |
| Fresnel s, p | r_s, r_p as in 5c; R = ½(R_s + R_p) unpolarized | Cornell P3330; G. A. Smith (Arizona); arXiv:2611.21281 Eq. 4-5 |
| R at normal incidence | ((n1 − n2)/(n1 + n2))² | Cornell P3330, slide 15 |
| Plate, non-absorbing, incoherent | T = (1 − R)/(1 + R) = 2n/(n² + 1) at normal incidence; per polarization off normal | SCHOTT TIE-35 Eq. 1.3/1.5; arXiv:2611.21281 Eq. 8-9 |
| Sphere multiplier | M = ρ/(1 − ρ(1 − f)); closed enclosure: total wall flux Φ/(1 − ρ) = Φ(1 + M) | Labsphere sphere guide EQ. 10, 13 |
| Lambertian disc, on axis | E = π L a²/(a² + d²) = π L sin²θ | Hyde, Bull. Bur. Stand. 3(1), Eq. 8; Howell B-12 + M = πL (Greivenkamp OPTI-502) |

## 8. Close-out B11 (2026-12-10): colour, dispersion, polarisation, lamp photometry files

### 8a. CIE 1931 2-degree colour-matching functions (CONFIRMED)
- Page: https://cie.co.at/datatable/cie-1931-colour-matching-functions-2-degree-observer - title "CIE 1931 colour-matching
  functions, 2 degree observer"; "CIE 1931 colour-matching functions (x_bar, y_bar, z_bar), 2 degree observer, 1 nm
  wavelength steps, original source: CIE 018:2019, Table 6". DOI 10.25039/CIE.DS.xvudnb9b; cite as "CIE 2019,
  Colour-matching functions of CIE 1931 standard colorimetric observer, International Commission on Illumination (CIE),
  Vienna, AT, DOI: 10.25039/CIE.DS.xvudnb9b".
- Data file: https://files.cie.co.at/Publications-datasets/CIE_xyz_1931_2deg.csv (1 nm). The app keeps every 5 nm row,
  380-780 nm, values exactly as printed: solverstudio/modules/optics/cie1931_2deg_5nm.csv.
- y_bar is the photopic luminous efficiency V(lambda) (the CIE 1924 function the 1931 observer adopted), so the luminous
  flux of a light is carried by Y; the lumens the user gives fix the scale, no 683 lm/W is needed.

### 8b. Standard illuminant A (CONFIRMED)
- https://en.wikipedia.org/wiki/Standard_illuminant: "the chromaticity coordinates using the standard observer are
  (x, y) = (0.44758, 0.40745)"; "Its relative spectral power distribution is that of a Planckian radiator at a
  temperature of approximately 2856 K." - the benchmark for a blackbody source's colour.

### 8c. Planck's law, second radiation constant (CONFIRMED)
- https://physics.nist.gov/cgi-bin/cuu/Value?c22ndrc: "1.438 776 877... x 10-2 m K", "(exact)" (2022 CODATA; the same
  exact value as 2018). Relative spectral radiance of a blackbody: M(lambda) ~ lambda^-5 / (exp(c2 / (lambda T)) - 1).

### 8d. Sellmeier dispersion (SECONDARY - the makers' sites refused automated reading)
- https://en.wikipedia.org/wiki/Sellmeier_equation, "Table of coefficients of Sellmeier equation" ("This equation
  consisting of three terms is commonly used"; "lambda is the vacuum wavelength" in micrometres):
  - "borosilicate crown glass (known as BK7)": B1 1.03961212 | B2 0.231792344 | B3 1.01046945 | C1 6.00069867x10-3 um2 |
    C2 2.00179144x10-2 um2 | C3 1.03560653x10^2 um2
  - "fused silica": B1 0.6961663 | B2 0.4079426 | B3 0.8974794 | C1 0.004679148 um2 | C2 0.01351206 um2 | C3 97.934 um2
- Checks (my calc): BK7 gives n = 1.516800 at the d line 587.5618 nm - the app's N-BK7 catalogue index 1.5168 (section
  2); the fused silica C values are the squares of Malitson's 0.0684043, 0.1162414, 9.896161 um (0.004679148, 0.01351206,
  97.934003) and give n_d = 1.458464.
- Not read: schott.com (HTTP 429 Too Many Requests) and refractiveindex.info (a bot-check page) - dropped, not worked
  around.

### 8e. IES LM-63 photometric files (CONFIRMED from public software documentation; the standard itself is licensed)
- Lighting Analysts, Photometric Toolbox: https://docs.agi32.com/PhotometricToolbox/Content/Open_Tool/iesna_lm-63_format.htm
  - "*TILT=<filespec> or INCLUDE or NONE"; "Lines marked with an "at sign" @ appear only if TILT=INCLUDE."
  - "*<# lamps><lumens/lamp><multiplier> <# vertical angles>", "<# horizontal angles><photometric type><units type>",
    "<width><length><height>", "*<ballast factor><ballast lamp factor><input watts>"
  - then "*<vertical angles>", "*<horizontal angles>", "*<candela values for all vertical angles at first horizontal
    angle>" ... "<candela values for all vertical angles at last horizontal angle>"
  - "Without keywords, all information preceding the TILT= line is read as descriptive information."
- Autodesk 3ds Max 2017 help, "IES Standard File Format":
  https://help.autodesk.com/cloudhelp/2017/ENU/3DSMax/files/GUID-EA0E3DE0-275C-42F7-83EC-429A37B2D501.htm, and AutoCAD
  2023 help, "About IES Standard File Format":
  https://help.autodesk.com/cloudhelp/2023/ENU/AutoCAD-Core/files/GUID-45CAAF1C-7C9D-49A7-B18D-00CA5E2ED380.htm (same
  wording; the LM-63-1991 layout):
  - lumens per lamp: "The initial rated lumens for the lamp used in the test or -1 if absolute photometry is used and the
    intensity values do not depend on different lamp ratings."
  - multiplier: "A multiplying factor for all the candela values in the file."
  - the web is "generated by a Type C goniometer"; "The poles of the web lie along the vertical axis, with the nadir
    corresponding to a vertical angle of zero degrees."; "The horizontal axis corresponds to a horizontal angle of zero
    degrees and is oriented parallel to the length of the luminaire."
  - vertical angles "listed in increasing order" (0 to 90: bottom hemisphere, 90 to 180: top, else 0 to 180);
    horizontal angles "listed in increasing order", the first 0; candela values per horizontal angle "starting with the
    value corresponding to the smallest vertical angle and moving up the associated vertical plane".
  - the last horizontal angle sets the symmetry: 0 - axially symmetric; 90 - symmetric in each quadrant; 180 - symmetric
    about a vertical plane; above 180 up to 360 - no lateral symmetry; any other value invalid.
- The app reads type C files (the photometric-type field 1, as in Autodesk's type C example). The lumens the study gives
  for the lamp scale the file's distribution (relative photometry); the file's own lumens (or -1) are reported.
- Exact check used: a point lamp with a tabulated intensity I(theta) gives E = I cos(theta) / d^2 on a plane at distance
  d (the inverse-square law of section 5) - cell by cell from the file's own table.

### 8f. Display colour: CIE XYZ -> sRGB (CONFIRMED; used for the colour picture only, never for a checked number)
- https://en.wikipedia.org/wiki/SRGB, section "Primaries": "The inverse conversion, from CIE XYZ to (linear) RGB, is
  obtained by inverting the matrix above"; the 2003 amendment's seven-digit matrix, rows [+3.2406255, -1.5372080,
  -0.4986286], [-0.9689307, +1.8757561, +0.0415175], [+0.0557101, -0.2040211, +1.0569959]; "the X, Y, and Z values must
  be scaled so that the Y of D65 ("white") is 1.0 (X = 0.9505, Y = 1.0000, Z = 1.0890)".
- Transfer function: R' = 12.92 R for R <= 0.0031308, R' = 1.055 R^(1/2.4) - 0.055 above ("same for all channels").
- White point "x = 0.3127, y = 0.3290 (D65)".
