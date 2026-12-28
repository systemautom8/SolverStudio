# Research data: radiation and light, the built-in numbers against published sources

Checked on 2026-12-25. When a number that the program brings with it is wrong, every solver gets the same wrong number
and they agree with each other, so comparing solvers cannot find it. This note compares the numbers themselves: all
numbers of the radiation shielding study and of the light studies (illumination, lens design) with sources that were
opened for this check. The check also wrote a list for programs, `tests/_out/validation/data_radiation.json`, with every
number, its sources, their addresses and the sentence or table row that was read. That folder is not part of the
repository; the tables below hold the same facts. Line numbers are those of the day of the check, while other work on
the same files went on.

## 1. Result

| Part | Numbers | Agree | Outside | Unsafe | Without a source | Choices of the model |
|---|---|---|---|---|---|---|
| Radiation shielding | 195 | 184 | 2 | 0 | 0 | 9 |
| Light: illumination and lens design | 319 | 302 | 3 | 0 | 0 | 14 |
| Together | 514 | 486 | 5 | 0 | 0 | 23 |

- Every built-in number that goes into a radiation result agrees with its source: densities, compositions, attenuation
  and absorption coefficients, buildup factors, natural abundances, constants.
- One number that goes into a light result is too high: the reflectance of the white coating Spectraflect (section 2.1).
- One input check is too wide: the wavelength range of catalogue glasses, two of the five entries (section 2.2).
- One remark is wrong, in two comments: the energies of lead's K x-rays, two of the five entries (section 2.3).
- "Choices of the model" are start values, cut-off energies and the like. They are not properties, so no source can
  confirm them.
- 414 numbers rest on two or more sources, 77 on one (section 6).

## 2. What should change

### 2.1 Barium sulphate coating (Labsphere Spectraflect): 0.98 should be 0.97 - `solverstudio/modules/optics/illum_model.py:62`

The maker contradicts itself, and the program calculates with the highest figure (its note names both texts):

- 2024 guide, text: "the coating is opaque with reflectance of >98% over the wavelength range from 400 to 1100 nm"
  (above 0.4 mm) [42];
- the same guide, specification: "Reflectivity: @ 600 nm 96 - 98%";
- 2019 data sheet, titled "Spectraflect 97%": ">96%" in its text, "@600 nm 97 - 98%" in its specification, and "Typical
  Minimum Reflectance Values" of 97.1 % at 400 nm, 97.4 % at 500 nm, 97.2 % at 600 nm and 96.8 % at 700 nm.

Taken by the one sentence alone, 0.98 would pass; by the maker's specifications it is the top of the range, and by the
table of the 2019 sheet it is 0.6 to 1.2 points too high. One reflection comes out 1 % too bright. In a closed white
box, where the light is reflected many times, the error grows: with openings of 5 % of the wall the light level comes
out 15 % too high (multiplier rho / (1 - 0.95 rho): 14.2 instead of 12.4). Proposed: 0.97, "typical 97 % from 400 to 700
nm (2024 guide: 96 - 98 % at 600 nm)".

### 2.2 Wavelengths for catalogue glasses: one range for all is wrong - `solverstudio/gui/param_domains.py:2304`

The window accepts 300 to 2500 nm and says "Catalogue glasses have dispersion data from 300 to 2500 nm". SCHOTT: "The
dispersion equation is only valid within the spectral region in which refractive indices are listed in the data sheet of
each glass." [27]

| Glass | Indices listed by SCHOTT, nm | Range in the glass file, nm |
|---|---|---|
| N-BK7 [25] | 312.6 to 2325.4 | 300 to 2500 |
| N-SF6 [26] | 404.7 to 2325.4 | 370 to 2500 |
| F2 | not opened | 320 to 2500 |
| N-SF11, N-SF57, SF57, LASF35 | not opened | 370 to 2500 |

Between 300 and 370 nm there are no data for the dense glasses, and N-SF6 passes no light at 365 nm. Both ray tracers
would continue the same formula and agree: for N-SF6 at 300 nm it gives 2.041 (1.865 at 404.7 nm). That is the very case
the check was written for, says its comment. At the upper end the maker's data stop at 2325.4 nm; the error there is
small. Proposed: take the range from the glass itself (the glass files of Optiland hold it as `wavelength_range`) and
name the glass and its range, for example "N-SF6 has dispersion data from 370 to 2500 nm: choose a wavelength in that
range".

### 2.3 K x-rays of lead: 73 to 88 keV, not 75 to 88 - two comments

`solverstudio/modules/radiation/geant4_point.py:178` and `solverstudio/modules/radiation/geant4_slab.py:274` say "lead K
x-rays (75-88 keV)". They leave out the line K-alpha-2 at 72.805 keV; the others are K-alpha-1 74.970 keV and K-beta up
to 87.59 keV, the K edge is at 88.0 keV [21][22]. No result changes: the calculation takes the lines from the data
files.

### 2.4 Right numbers with a wrong or missing word

- `solverstudio/gui/param_domains.py:1516` and `solverstudio/modules/systems/domains.py:834` call the attenuation
  coefficients "NIST XCOM". They are those of the Hubbell and Seltzer tables, a separate NIST database; four of the 15
  differ from XCOM in the last digit (at most 0.06 %).
- Polyethylene (`solverstudio/modules/systems/domains.py:828`) is calculated with 0.93 g/cm3, which the window does not
  say. High-density polyethylene has 0.944 to 0.965, low-density 0.917 to 0.930 g/cm3 [4]. A high-density shield stops a
  little more than calculated, the lightest low-density grade (1.4 % lighter) a little less. The window should show the
  density.
- `solverstudio/modules/systems/domains.py:821` and `solverstudio/modules/radiation/own_mc.py:11` point to
  `docs/research_no_wsl_radiation.md`. That file does not exist: its text is section 10 of `docs/research_no_wsl.md`.
- `solverstudio/modules/optics/illum_spectra.py:8` says that the glass makers' sites refused automated reading. SCHOTT's
  and Heraeus's sheets can be read, and they confirm the coefficients (section 5.2).
- `solverstudio/modules/radiation/endf_data.py:27` repeats OpenMC's citation with the year 2013. The report on the
  isotopic compositions "2013" appeared in 2016 (Pure and Applied Chemistry 88, 293-306) [18].
- `solverstudio/modules/radiation/own_mc.py:185` says that the random numbers lie in (0, 1). They lie in (0, 1]: the
  divisor 2^53 + 1 is rounded to 2^53. Harmless: a path of length zero once in 9e15 draws.
- The two Alanod sheets (`solverstudio/modules/optics/illum_model.py:50`) stand under "specular reflectance", but 94 %
  and 98 % are total reflectances of which up to 12 points are diffuse. The note under the choice says so. The light
  sent in the mirror direction can be up to 13 % less than calculated; the total light is right.

## 3. How it was checked

- Limits, fixed before the check: density 1 %; attenuation coefficients and cross sections 3 %; refractive index 0.0002;
  constants of nature to all digits given; tables taken from a report digit by digit. No limit was given for
  reflectances. The rule used: the value must be the printed value of its source, and the program must say whether that
  is a minimum or a typical value, and for which wavelengths.
- 969 references. A script searched each quotation in the text of its source; none was missing. For 54 the text layer of
  the PDF mixes up the columns: these rows were read on the rendered page.
- Tables were read by script from the source and compared as numbers; the CIE table also as printed characters.
- Where a source gives the ingredients and not the number itself, the number was calculated here; the tables say so.
- No solver, mesh or test ran, and no file of the program was changed.

## 4. Radiation shielding

### 4.1 Materials: `RAD_MATERIALS`, `solverstudio/modules/systems/domains.py:823` and the lines after it

| Material | Program, g/cm3 | Sources, the better one first |
|---|---|---|
| iron | 7.874 | 7.874 [1]; 7.874 [3] |
| lead | 11.35 | 11.35 [1]; 11.35 [3] |
| aluminium | 2.699 | 2.699 [1]; 2.699 [3] |
| water | 1 | 1 [1]; 1 [3]; 0.997 [4] |
| polyethylene | 0.93 | 0.93 [1]; 0.93 [4]; 0.89 [3]; 0.94 [5] |

In every row the program's value is that of the first source. Compositions: iron, lead, aluminium as pure elements;
water H2O and polyethylene CH2 follow from NIST's weight fractions (ratios 2.000) and from PNNL's atom fractions. The
Geant4 materials named in the table (G4_Fe, G4_Pb, G4_Al, G4_WATER) have the same densities. Geant4's own polyethylene
has 0.94 g/cm3, as the comment says; the program therefore builds it from atoms with 0.93.

### 4.2 Attenuation of photons: `NIST_MU`, `solverstudio/modules/systems/domains.py:836`

Mass attenuation coefficient with coherent scattering, cm2/g. All 15 are the printed digits of source [1].

| Material | 0.5 MeV: program / XCOM [2] | 1 MeV: program / XCOM [2] | 2 MeV: program / XCOM [2] |
|---|---|---|---|
| iron | 0.08414 / 0.08415 (-0.01 %) | 0.05995 / 0.05995 | 0.04265 / 0.04265 |
| lead | 0.16140 / 0.16130 (+0.06 %) | 0.07102 / 0.07102 | 0.04606 / 0.04607 (-0.02 %) |
| aluminium | 0.08445 / 0.08445 | 0.06146 / 0.06146 | 0.04324 / 0.04324 |
| water | 0.09687 / 0.09687 | 0.07072 / 0.07072 | 0.04942 / 0.04942 |
| polyethylene | 0.09947 / 0.09947 | 0.07262 / 0.07263 (-0.01 %) | 0.05064 / 0.05064 |

### 4.3 Buildup factors at 1 MeV: `NUREG_B_1MEV`, `GW_B_1MEV`, `solverstudio/modules/systems/domains.py:848` and the lines after it

Point source in an infinite medium. "Table": the program's exposure buildup, equal to Table 3 of NUREG/CR-5740 [7] in
all 30 values. "Fit": the same report's fitted formula (its Table 5.1), calculated here; the report prints largest
deviations of 1.55 % (water), 1.16 % (iron) and 0.8 % (lead). "Dose": the program's second set, equal to ANL-6000 [8] in
all 15 values; an older calculation of another quantity, so it need not agree with the first.

| Mean free paths | Water: table | fit | dose | Iron: table | fit | dose | Lead: table | fit | dose |
|---|---|---|---|---|---|---|---|---|---|
| 0.5 | 1.47 | 1.49 | - | 1.41 | 1.39 | - | 1.2 | 1.19 | - |
| 1 | 2.08 | 2.1 | 2.13 | 1.85 | 1.84 | 1.87 | 1.38 | 1.37 | 1.37 |
| 2 | 3.62 | 3.6 | 3.71 | 2.85 | 2.86 | 2.89 | 1.68 | 1.68 | 1.69 |
| 3 | 5.5 | 5.43 | - | 4 | 4.02 | - | 1.95 | 1.95 | - |
| 4 | 7.68 | 7.58 | 7.68 | 5.3 | 5.32 | 5.39 | 2.19 | 2.21 | 2.26 |
| 5 | 10.1 | 10.0 | - | 6.74 | 6.75 | - | 2.43 | 2.44 | - |
| 6 | 12.8 | 12.8 | - | 8.31 | 8.31 | - | 2.66 | 2.67 | - |
| 7 | 15.8 | 15.8 | 16.2 | 10 | 10.0 | 10.2 | 2.89 | 2.89 | 3.02 |
| 8 | 19 | 19.1 | - | 11.8 | 11.8 | - | 3.1 | 3.09 | - |
| 10 | 26.1 | 26.4 | 27.1 | 15.8 | 15.7 | 16.2 | 3.51 | 3.49 | 3.74 |

Attenuation at 1 MeV without coherent scattering, `NUREG_MU_NC_1MEV` (`solverstudio/modules/systems/domains.py:859`),
cm2/g: water 0.07062 (XCOM 0.07066, -0.06 %); iron 0.05957 (XCOM 0.05951, +0.10 %); lead 0.06844 (XCOM 0.06803, +0.60
%). All three are the printed digits of NUREG/CR-5740, Table 1a. The window's tip gives mean free paths of 14.2 cm in
water, 2.14 in iron and 1.30 in lead. They follow from the ENDF/B-VIII.0 coefficients that the codes load
(`docs/research_closeout_em_radiation.md`, B9-4). The published ones give 14.15, 2.13 and 1.30 cm (XCOM) or 14.16, 2.13
and 1.29 cm (NUREG): at most 1 % apart. The remark in the program that the coefficients of NUREG and ENDF "differ by at
most 0.7 %" holds.

### 4.4 Response of air: `AIR_MU_EN`, `solverstudio/modules/systems/domains.py:862` and the lines after it

Mass energy-absorption coefficient of dry air, cm2/g: all 20 are the printed digits of the NIST table [1]. The older
table of NUREG/CR-5740 [7] is up to 2.6 % away at low energies and has no row for 1.25 MeV.

| MeV | Program = NIST | NUREG | Difference | MeV | Program = NIST | NUREG | Difference |
|---|---|---|---|---|---|---|---|
| 0.01 | 4.742 | 4.64 | +2.2 % | 0.2 | 0.02672 | 0.02672 | 0 |
| 0.015 | 1.334 | 1.3 | +2.6 % | 0.3 | 0.02872 | 0.02872 | 0 |
| 0.02 | 0.5389 | 0.5255 | +2.5 % | 0.4 | 0.02949 | 0.02949 | 0 |
| 0.03 | 0.1537 | 0.1501 | +2.4 % | 0.5 | 0.02966 | 0.02966 | 0 |
| 0.04 | 0.06833 | 0.06694 | +2.1 % | 0.6 | 0.02953 | 0.02953 | 0 |
| 0.05 | 0.04098 | 0.04031 | +1.7 % | 0.8 | 0.02882 | 0.02882 | 0 |
| 0.06 | 0.03041 | 0.03004 | +1.2 % | 1 | 0.02789 | 0.02787 | +0.1 % |
| 0.08 | 0.02407 | 0.02393 | +0.6 % | 1.25 | 0.02666 | - | - |
| 0.1 | 0.02325 | 0.02318 | +0.3 % | 1.5 | 0.02547 | 0.02545 | +0.1 % |
| 0.15 | 0.02496 | 0.02494 | +0.1 % | 2 | 0.02345 | 0.02342 | +0.1 % |

### 4.5 Neutrons of 14 MeV: `JENDL5_SIGMA_T_14MEV`, `solverstudio/modules/systems/domains.py:867`

Total macroscopic cross section, 1/cm, calculated here from the isotopes' totals, NIST's atomic masses and the program's
densities and abundances. The program shows these numbers for information; no pass or fail depends on them.

| Material | Program | JENDL-5, calculated here | Deviation | JENDL-4.0, calculated here | Difference |
|---|---|---|---|---|---|
| water | 0.09982 | 0.09982 [9] | 0 | 0.09984 [10] | -0.02 % |
| polyethylene | 0.10705 | 0.10705 [9] | 0 | 0.10699 [10] | +0.06 % |
| iron | 0.22134 | 0.22134 [9] | 0 | 0.21991 [10] | +0.65 % |
| lead | 0.17472 | 0.1747 [9] | +0.01 % | 0.17521 [10] | -0.28 % |

The start value of 14.1 MeV for neutrons from deuterium and tritium is what the IAEA prints [11]; for deuterons at rest
the masses give 14.03 MeV. The highest energy offered, 20 MeV, is where Geant4's high-precision neutron data end [5].

### 4.6 Constants

| Constant | Where | Program | Sources |
|---|---|---|---|
| Avogadro constant x 1e-24 | `endf_data.py:23` | 0.602214076 | 0.602214076 [12]; 0.602214076 [15] |
| neutron mass, u | `endf_data.py:24` | 1.00866491595 | 1.00866491595 [13]; 1.00866491595 [15]; 1.00866491606 [12] |
| electron rest energy, eV | `own_mc.py:49` | 510998.95069 | 510998.95069 [12]; 510998.95 [13] |
| h c, eV Angstrom | `own_mc.py:50` | 12398.41984332003 | 12398.41984332003 [14]; 12398.41984330000 [12] |
| speed of light, cm/ns | `own_mc.py:51` | 29.9792458 | 29.9792458 [12]; 29.9792458 [14] |
| neutron rest energy, MeV | `param_domains.py:1305` | 939.56542 | 939.56542194 [12]; 939.56542052 [13] |
| second radiation constant, m K | `illum_spectra.py:23` | 0.01438776877 | 0.01438776877 [12]; 0.01438776877 [13] |

The neutron mass is the CODATA 2018 value, the electron's rest energy the CODATA 2022 value: two editions side by side,
which differ in the tenth digit. No result depends on it. The constants repeated in `xs_lib.py` and in the window have
the same digits.

### 4.7 Natural abundances: `NATURAL_ABUNDANCE`, `solverstudio/modules/radiation/endf_data.py:29` and the lines after it

The program takes OpenMC 0.15.3's table (all 16 values equal to it). For hydrogen, carbon and oxygen IUPAC gives only an
interval, because the elements vary in nature; the table then holds the best single measurement, not NIST's
representative value.

| Isotope | Program | Source | NIST, representative | Difference |
|---|---|---|---|---|
| H1 | 0.99984426 | 0.99984426 [17] best measurement | 0.999885 [16] | -0.0041 % |
| H2 | 0.00015574 | 0.00015574 [17] best measurement | 0.000115 [16] | +35 % |
| C12 | 0.988922 | 0.988922 [19] best measurement | 0.9893 [16] | -0.038 % |
| C13 | 0.011078 | 0.011078 [19] best measurement | 0.0107 [16] | +3.5 % |
| O16 | 0.9976206 | 0.9976206 [17] best measurement | 0.99757 [16] | +0.0051 % |
| O17 | 0.000379 | 0.000379 [17] best measurement | 0.00038 [16] | -0.26 % |
| O18 | 0.0020004 | 0.0020004 [17] best measurement | 0.00205 [16] | -2.4 % |
| Al27 | 1 | 1 [16] representative | 1 [16] | 0 |
| Fe54 | 0.05845 | 0.05845 [16] representative | 0.05845 [16] | 0 |
| Fe56 | 0.91754 | 0.91754 [16] representative | 0.91754 [16] | 0 |
| Fe57 | 0.02119 | 0.02119 [16] representative | 0.02119 [16] | 0 |
| Fe58 | 0.00282 | 0.00282 [16] representative | 0.00282 [16] | 0 |
| Pb204 | 0.014 | 0.014 [16] representative | 0.014 [16] | 0 |
| Pb206 | 0.241 | 0.241 [16] representative | 0.241 [16] | 0 |
| Pb207 | 0.221 | 0.221 [16] representative | 0.221 [16] | 0 |
| Pb208 | 0.524 | 0.524 [16] representative | 0.524 [16] | 0 |

The differences to NIST's representative values are large only for rare isotopes: +35 % for H-2, which makes up 0.016 %
of hydrogen (the best measurement was made on ocean water), +3.5 % for C-13, -2.4 % for O-18. The share of the main
isotope changes by less than 0.04 % in each of the three elements, so no result depends on the choice. Lead varies from
ore to ore: since 2020 the commission gives only intervals for its isotopes and its atomic weight [18]. The program's
values are the earlier representative ones.

### 4.8 Numbers of the particle codes

- Subshell numbers of the ENDF-6 format, `solverstudio/modules/radiation/own_mc.py:55`: all 39, from 1 = K to 39 = Q3,
  follow the format's manual [20].
- Lead in the comment beside them (`solverstudio/modules/radiation/own_mc.py:54`): K edge 88011 eV, L2 edge 15206 eV,
  their difference 72805 eV. NIST: 88 012.8 and 15 206.12 eV by theory, 72 805.42 eV measured [21]; X-Ray Data Booklet:
  88 005, 15 200 and 72 804.2 eV [22]. Iron's K-alpha line of 6.4 keV
  (`solverstudio/modules/radiation/geant4_slab.py:150`) is 6.404 keV in both.
- Random numbers: xoshiro256+ and splitmix64 (`solverstudio/modules/radiation/own_mc.py:187`) and the multiplier of
  xorshift64* have the constants of their authors [23][24].
- Compton scattering, Kahn's rejection (`solverstudio/modules/radiation/own_mc.py:315`): the coefficients are those of
  OpenMC 0.15.3 [15]. A test calculation with 2 million samples at 0.02, 0.1, 0.5, 1 and 2 MeV gave the mean cosine of
  the Klein-Nishina formula within 1.2 standard errors.
- Geant4: default production cut 0.7 mm, high-precision neutron models up to 20 MeV, neutron time cut of 10
  microseconds, as its manuals and its printed output say [5][6]. Annihilation photons of 0.511 MeV: 0.510 998 950 69
  MeV, rounded.
- Element names, atomic numbers and the list of the 16 natural isotopes are complete and right [16].

## 5. Light

### 5.1 Refractive index n_d: `GLASSES`, `solverstudio/modules/optics/illum_model.py:31` and the lines after it

| Material | Program | Sources, the better one first |
|---|---|---|
| N-BK7 | 1.5168 | 1.5168 [25]; 1.5168 [28] |
| fused silica (Suprasil) | 1.4585 | 1.4585 [29]; 1.45846 [28] |
| acrylic (PLEXIGLAS) | 1.491 | 1.491 [30]; 1.491 [31] |
| polycarbonate | 1.585 | 1.585 [31]; 1.586 [32]; 1.586 [33]; 1.584 [33] |
| float glass | 1.523 | 1.523 [34]; 1.523 [35] |

In every row the program's value is that of the first source. The sources for acrylic, polycarbonate and float glass
print three decimals, so these are known to about 0.001, not to the 0.0002 of the limit. For polycarbonate the makers
print 1.584 to 1.586 depending on the grade; 0.001 changes a lens's focal length by 0.17 %.

### 5.2 Dispersion: Sellmeier coefficients, `solverstudio/modules/optics/illum_spectra.py:42` and the next line

| Coefficient | N-BK7: program | SCHOTT | Fused silica: program | Malitson |
|---|---|---|---|---|
| B1 | 1.03961212 | 1.03961212 [25] | 0.6961663 | 0.6961663 [28] |
| B2 | 0.231792344 | 0.231792344 [25] | 0.4079426 | 0.4079426 [28] |
| B3 | 1.01046945 | 1.01046945 [25] | 0.8974794 | 0.8974794 [28] |
| C1 | 0.00600069867 | 0.006000699 [25] | 0.004679148 | 0.00467914826 [28] |
| C2 | 0.0200179144 | 0.0200179144 [25] | 0.01351206 | 0.01351206307 [28] |
| C3 | 103.560653 | 103.560653 [25] | 97.934 | 97.93400254 [28] |

B has no unit, C is in square micrometres. SCHOTT rounds C1 to nine decimals; the program's further digits are those of
SCHOTT's catalogue file of 2017 [28]. For fused silica the program holds the squares of Malitson's printed wavelengths,
rounded; that changes the index by less than 0.0000001. The program's formula gives all 20 indices of the N-BK7 sheet
(312.6 to 2325.4 nm) to the printed digit, at the exact wavelengths of the lines [27]. Heraeus's own coefficients [29]
give the same index as Malitson's within 0.00001 from 360 to 830 nm.

### 5.3 Mirrors: `MIRRORS`, `solverstudio/modules/optics/illum_model.py:44` and the lines after it

Reflectance. The program names maker, band and "minimum" for each; the first source is that maker.

| Mirror | Program | Sources |
|---|---|---|
| protected aluminium, average 400-700 nm | 0.85 | 0.85 [36]; 0.82 to 0.92 [37]; 0.914 [28] |
| enhanced aluminium, average 450-650 nm | 0.95 | 0.95 [36]; 0.94 [38] |
| protected silver, average 450-800 nm | 0.98 | 0.98 [36]; 0.975 [38]; 0.94 to 0.97 [37]; 0.988 [28] |
| Alanod MIRO 4, total light reflection | 0.94 | 0.94 [39]; 0.95 [40] |
| Alanod MIRO-SILVER 4, total light reflection | 0.98 | 0.98 [39]; 0.98 [41] |

Conditions differ from maker to maker: OptoSigma averages enhanced aluminium over 400-700 nm at 45 degrees and silver
over 450-2000 nm; LAYERTEC's figures are for its standard mirrors in the visible. The last value for aluminium and for
silver is the bare metal's, calculated here from its optical constants. A protected silver mirror of another maker can
be 0.5 to 4 points below the program's 0.98; its own value can be entered.

### 5.4 Matte surfaces: `DIFFUSE`, `solverstudio/modules/optics/illum_model.py:60` and the lines after it

| Surface | Program | Sources | Verdict |
|---|---|---|---|
| Spectralon (Labsphere) | 0.99 | 0.99 [42]; 0.994 [43] (pressed PTFE powder) | agrees: "generally >99%", 0.98 at 400 nm |
| Spectraflect (Labsphere) | 0.98 | 0.96 to 0.98; >0.98; 0.972 [42] | outside, section 2.1 |
| flat white paint, LRV 92 | 0.92 | 0.92 [44]; 0.88 [45] (another paint) | agrees for the paint it names |

### 5.5 Colour

- CIE 1931 2-degree observer, `solverstudio/modules/optics/cie1931_2deg_5nm.csv`, 380 to 780 nm: 243 of 243 values equal
  the CIE data set character by character [49], and a second collection as numbers [50]. The middle column is V(lambda),
  with its peak of 1 at 555 nm.
- Incandescent light, 2856 K (`solverstudio/modules/optics/illum_spectra.py:36`): the temperature of CIE illuminant A
  [48]. The program's Planck curve follows the CIE's own table of that illuminant within 0.075 % from 380 to 780 nm;
  colour x, y 0.4475, 0.4074 against 0.4476, 0.4074.
- sRGB, `solverstudio/modules/optics/illum_spectra.py:96` and the lines after it: the nine matrix numbers and the five
  of the curve are the printed digits of the International Color Consortium's sheet on IEC 61966-2-1 [51]. The W3C's
  fractions differ by at most 0.14 % [52]. Used for the picture only.

### 5.6 Lens study, example and texts

- Start wavelength 587.56 nm (`solverstudio/modules/optics/core.py:25`): the helium d line, 587.5618 nm [27].
- The example of what the model without polarisation leaves out (`solverstudio/modules/optics/illum_model.py:11`): an
  N-BK7 plate at 45 degrees passes 0.9033, by averaging 0.9001, a difference of 0.36 %. Recalculated with Fresnel's
  equations: 0.90330, 0.90007, 0.358 % [46][47].
- The worked example's focal length of about 48 mm (`solverstudio/modules/optics/illum_example.py:5`): 24.8 mm / 0.5168
  = 47.99 mm.

## 6. Where the evidence is thin

77 numbers rest on one source:

| Numbers | How many | Source |
|---|---|---|
| Buildup factors at 0.5, 3, 5, 6 and 8 mean free paths | 15 | [7], the second publication (dose) has no value there; the report's fitted formula agrees, but it was fitted to the same table |
| Response of air at 1.25 MeV | 1 | [1], the older table has no row there |
| Iron, lead and aluminium as pure elements | 3 | [1] |
| Names and densities of the Geant4 materials | 5 | [5], Geant4's own list |
| Atomic numbers, element names, list of the isotopes | 19 | [16] |
| Subshell numbers | 7 | [20], the manual of the format |
| Constants of the random number generators | 12 | [23] [24], the authors' own code or paper |
| Kahn's coefficients | 3 | [15], OpenMC's code, and the test calculation of section 4.8 |
| Limits and time cut of Geant4 | 3 | [5] [6], its manuals and its printed output |
| The remark "at most 0.7 %" | 1 | [2], XCOM |
| Spectraflect | 1 | [42], two sheets of the maker |
| Lens study: start index and wavelengths, focal length of the example | 4 | [25] [27], SCHOTT |
| 555 nm as the peak of V(lambda) | 3 | [49], the CIE data set |

Elsewhere the second source is not fully independent, or the value holds for one product only:

- The JENDL-5 cross sections: the second source is an older evaluation by the same laboratory.
- MIRO-SILVER 4: the second source repeats the maker.
- Polyethylene, paint, polycarbonate and the protected silver mirror: right for the product named, different for others.
- The IEC standard on sRGB is not free; the International Color Consortium's sheet stands in for it.

## 7. What the program does not contain

- No factors that turn radiation into dose for people. The only response is that of air, energy x mu_en/rho (section
  4.4). A result is not a dose to a person, and no limit for people can be read from it.
- No list of radioactive sources such as cobalt-60 or caesium-137: the user enters the energy.
- No efficacies of lamps (lumens per watt): the user enters the lumens.

## 8. What was not checked

- The nuclear data files themselves (ENDF/B-VIII.0, Geant4's G4NDL and its photon data) that the codes read.
- The glass catalogues inside Optiland and ray-optics, except the wavelength ranges of seven glasses.
- The physics of the codes, and whether cut-offs, tolerances and grids are chosen well.
- Emissivities for heat radiation in the electronics study: another part of this check.

## 9. Sites that could not be read

Some sites refuse automated reading or did not answer. They were left alone, and another source was used: RAND (RM-1237,
Kahn's report), the NRL plasma formulary, ITER, IUPAC, the Max Planck repository, De Gruyter, the NC State repository,
SphereOptics, DirectIndustry, Newport, Thorlabs, the Colour and Vision Research Laboratory, edmundoptics.com (its .eu
site can be read), eScholarship and Guardian Glass.

## 10. Sources

All opened on 2026-12-25. Where an entry stands for several pages, the address is their common beginning.

1. NIST, Tables of X-Ray Mass Attenuation Coefficients and Mass Energy-Absorption Coefficients (J. H. Hubbell and S. M.
   Seltzer, NISTIR 5632).
   <https://physics.nist.gov/PhysRefData/XrayMassCoef/> (8 pages)
2. NIST XCOM, Photon Cross Sections Database (NBSIR 87-3597, web version; the values are the output for each material).
   <https://physics.nist.gov/PhysRefData/Xcom/html/xcom1.html>
3. Particle Data Group, Atomic and Nuclear Properties of Materials (2024).
   <https://pdg.lbl.gov/2024/AtomicNuclearProperties/HTML/> (5 pages)
4. PNNL-15870 Rev. 2, Compendium of Material Composition Data for Radiation Transport Modeling.
   <https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-15870Rev2.pdf>
5. Geant4 user documentation: Material Names; Physics Processes; Guide for Physics Lists, QGSP_BIC; Physics Reference
   Manual, Low Energy Neutron Interactions.
   <https://geant4-userdoc.web.cern.ch/UsersGuides/> (4 pages)
6. Geant4, printed output of its examples B4d and TestEm3.
   <https://raw.githubusercontent.com/Geant4/geant4/master/examples/> (2 pages)
7. NUREG/CR-5740 (ORNL/RSIC-49/R1), D. K. Trubey, New Gamma-Ray Buildup Factor Data for Point Kernel Calculations:
   ANS-6.4.3 Standard Reference Data (1991).
   <https://www.osti.gov/servlets/purl/5441669>
8. ANL-6000, M. Grotenhuis (1959), Table 5.6: the dose buildup factors of H. Goldstein and J. E. Wilkins, NYO-3075
   (1954).
   <https://digital.library.unt.edu/ark:/67531/metadc1021062/m2/1/high_res_d/4256558.pdf>
9. JAEA Nuclear Data Center, tables of cross sections from JENDL-5 (one page per isotope).
   <https://wwwndc.jaea.go.jp/jendl/j5/elm/Table/> (4 pages)
10. JAEA Nuclear Data Center, tables of cross sections from JENDL-4.0 (one page per isotope).
   <https://wwwndc.jaea.go.jp/cgi-bin/Tab80WWW.cgi> (4 pages)
11. IAEA Radiation Technology Reports No. 1, Neutron Generators for Analytical Purposes (2012).
   <https://www-pub.iaea.org/MTCD/publications/PDF/P1535_web.pdf>
12. NIST, CODATA 2022 recommended values of the fundamental constants, complete list.
   <https://physics.nist.gov/cuu/Constants/Table/allascii.txt>
13. NIST, CODATA 2018 recommended values, archived list.
   <https://physics.nist.gov/cuu/Constants/ArchiveASCII/allascii_2018.txt>
14. BIPM, SI defining constants.
   <https://www.bipm.org/en/measurement-units/si-defining-constants>
15. OpenMC 0.15.3, source text: include/openmc/constants.h, openmc/data/data.py, src/photon.cpp.
   <https://raw.githubusercontent.com/openmc-dev/openmc/v0.15.3/> (3 pages)
16. NIST, Atomic Weights and Isotopic Compositions (one page per element).
   <https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl> (7 pages)
17. USGS Water-Resources Investigations Report 01-4222, T. B. Coplen et al. (2002).
   <https://pubs.usgs.gov/wri/wri014222/pdf/wri01-4222.pdf>
18. Commission on Isotopic Abundances and Atomic Weights (IUPAC): Hydrogen; Lead; Isotopic Abundances of the Elements.
   <https://www.ciaaw.org/> (3 pages)
19. IUPAC, Atomic Weights of the Elements 1991, J. Phys. Chem. Ref. Data 22, 1571 (1993).
   <https://srd.nist.gov/jpcrdreprint/1.555933.pdf>
20. ENDF-6 Formats Manual, ENDF-102, BNL-224854-2023-INRE (2023).
   <https://www.nndc.bnl.gov/endfdocs/ENDF-102-2023.pdf>
21. NIST, X-Ray Transition Energies Database (SRD 128), lead and iron.
   <https://physics.nist.gov/cgi-bin/XrayTrans/search.pl> (4 pages)
22. Lawrence Berkeley National Laboratory, X-Ray Data Booklet, Tables 1-1 and 1-2.
   <https://xdb.lbl.gov/Section1/> (2 pages)
23. D. Blackman and S. Vigna, xoshiro256plus.c and splitmix64.c (the authors' own code).
   <https://prng.di.unimi.it/> (2 pages)
24. S. Vigna, An experimental exploration of Marsaglia's xorshift generators, scrambled.
   <https://arxiv.org/pdf/1402.6246>
25. SCHOTT, data sheet N-BK7 (1 December 2023).
   <https://media.schott.com/api/public/content/41e799d0bf874807a0bb8e702fbb75b5>
26. SCHOTT, data sheet N-SF6 (1 June 2018).
   <https://media.schott.com/api/public/content/71867e8f4d09454b9ed013ea40429b29>
27. SCHOTT, Technical Information TIE-29, Refractive Index and Dispersion.
   <https://media.schott.com/api/public/content/aaa572afd854434fb7b3faa4bc46103f>
28. refractiveindex.info database (a collection): SCHOTT N-BK7 and N-SF6; I. H. Malitson, J. Opt. Soc. Am. 55, 1205
   (1965); A. D. Rakic, Appl. Opt. 34, 4755 (1995); P. B. Johnson and R. W. Christy, Phys. Rev. B 6, 4370 (1972).
   <https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/main/database/data/> (5 pages)
29. Heraeus, Quartz Glass for Optics - Data and Properties (December 2019), copy at a distributor.
   <https://www.vitrocom.com/wp-content/uploads/2025/02/Heraeus-Suprasil-Data-Sheet.pdf>
30. PLEXIGLAS GS / XT, Technical Information 211-1 (April 2025).
   <https://www.plexiglas.de/files/plexiglas-content/pdf/technische-informationen/211-1-EN-PLEXIGLAS-GS-XT.pdf>
31. N. Sultanova, S. Kasarova, I. Nikolov, Acta Physica Polonica A 116, 585 (2009).
   <https://przyrbwn.icm.edu.pl/APP/PDF/116/a116z442.pdf>
32. SABIC, LEXAN OQ4320 data sheet, copy at a distributor.
   <https://sushengpolymer.com/media/pdf/KIZd3d_LEXAN-OQ4320-resin.pdf>
33. Covestro, Makrolon 2408 and Makrolon LED2245.
   <https://solutions.covestro.com/en/products/makrolon/> (2 pages)
34. Pilkington, ATS-129 Properties of Soda-Lime-Silica Float Glass (April 2025).
   <https://www.pilkington.com/-/media/pilkington/site-content/usa/window-manufacturers/technical-bulletins/ats-129---properties-of-soda-lime-silica-float-glass.pdf>
35. M. Rubin, Solar Energy Materials 12, 275 (1985), as tabulated by L. Pilon's laboratory, UCLA.
   <https://www.seas.ucla.edu/~pilon/Publications/DataDownloads/SodaLimesilicateGlass_index_web.pdf>
36. Edmund Optics, Metallic Mirror Coatings, Table 1.
   <https://www.edmundoptics.eu/knowledge-center/application-notes/optics/metallic-mirror-coatings/>
37. LAYERTEC, Front Surface Aluminum Mirrors and Front Surface Silver Mirrors.
   <https://www.layertec.de/en/coatings/metallic-coatings/> (2 pages)
38. OptoSigma, Enhanced Aluminum Mirror TFAE-12.7C05-10-550 and Silver Mirror TFAG-12.7C05-10.
   <https://www.optosigma.com/us_en/products/optics/mirrors/broadband-metallic-mirrors/> (2 pages)
39. Alanod, product data sheets MIRO 4 (4700/0058/004/12.25) and MIRO-SILVER 4 (4700/0057/001/08.13).
   <https://alanod.com/_Resources/Persistent/> (2 pages)
40. Anomet (distributor), Anolux MIRO IV 4400 GP technical data sheet (2004), copy at Jefferson Lab.
   <https://hallaweb.jlab.org/tech/Detectors/public_html/manuals/data_sheets-manuals/A-C/A/anomet/Anolux%20MIRO%204400%20GP.pdf>
41. MaterialDistrict (a collection), MIRO SILVER.
   <https://materialdistrict.com/material/miro-silver/>
42. Labsphere: Spectralon Technical Guide (2023); Reflectance Coatings and Materials Technical Guide, Rev. 04 (2024);
   Spectraflect data sheet (2019).
   <https://www.labsphere.com/wp-content/uploads/> (3 pages)
43. NIST SP 250-48 (1998), with V. R. Weidner and J. J. Hsia, J. Opt. Soc. Am. 71, 856 (1981).
   <https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nistspecialpublication250-48.pdf>
44. Sherwin-Williams, Premium Ceiling Paint, flat white, data sheet (October 2023).
   <https://www.sherwin-williams.com/document/PDS/en/035777983133/>
45. Fleetwood, F323 Ceiling Paint, data sheet.
   <https://www.fleetwood.ie/wp-content/uploads/2023/05/F323-Ceiling-Paint.pdf>
46. G. A. Smith, Fresnel Equations, University of Arizona.
   <https://webs.optics.arizona.edu/gsmith/Fresnel.html>
47. V. E. Alexopoulou et al., A database of optical and thermal-radiative behaviour of materials under solar radiation
   (preprint, November 2026).
   <https://arxiv.org/pdf/2611.21281>
48. NIST SP 250-37, Photometric Calibrations (1997).
   <https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nistspecialpublication250-37.pdf>
49. CIE data sets: colour-matching functions of the CIE 1931 standard observer (DOI 10.25039/CIE.DS.xvudnb9b); standard
   illuminant A, 1 nm.
   <https://files.cie.co.at/Publications-datasets/> (2 pages)
50. colour-science for Python, cmfs.py (a collection).
   <https://raw.githubusercontent.com/colour-science/colour/> (2 pages)
51. International Color Consortium, How to interpret the sRGB color space (specified in IEC 61966-2-1) for ICC profiles.
   <https://registry.color.org/rgb-registry/files/sRGB.pdf>
52. W3C, CSS Color Module Level 4.
   <https://www.w3.org/TR/css-color-4/>
