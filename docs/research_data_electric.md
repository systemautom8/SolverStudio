# Built-in numbers checked against published sources: electricity, magnetism, radio, battery, corrosion, presets

Checked on 2026-12-25; the line numbers are those of the program files at 05:36 on that day. The files were being edited
at the same time. No program file was changed for this check, and no solver, mesh or test was run. The same facts with a
quotation for every reference value: `tests/_out/validation/data_electric.json` (one object per number; a working file,
not part of the repository).

Why this check: all solvers of a study receive the same built-in numbers. A wrong one fools them all in the same way, so
comparing solvers can never find it.

## Result

| Verdict | Numbers |
|---|---|
| agrees with its source within the limit | 440 |
| outside the limit | 32 |
| unsafe | 1 |
| no source found | 15 |
| not a material value (geometry, loads, settings of the numerical method) | 71 |
| **all** | **559** |

473 numbers were compared with a source: 304 with two or more, 169 with one.

What needs a change, the worst first:

1. **Unsafe: a new electric study gives a steel part the electrical conductivity of copper**
   (`solverstudio/modules/structural/model.py:223`). It is 8.7 times too high for the program's own steel. With a given
   current the part comes out with about a ninth of its real Joule heat.
2. Outside: "the maker's limit is 60 °C" for the battery cell (`solverstudio/modules/systems/domains.py:177`,
   `solverstudio/gui/param_domains.py:691`). The maker's later data sheet ends the operating range at 55 °C; its
   handling rules allow 60 °C. The program names neither.
3. Outside: the hints "aluminium 3.5e7" and "graphite ~1e5" S/m name no grade, and the grades differ by far more than
   the limit (`solverstudio/gui/structural_ws.py:3271`, `solverstudio/gui/structural_ws.py:3272`).
4. Outside, small: the text of a coaxial port uses 60 Ω instead of 59.958 Ω; the pendulum uses 9.81 m/s² and calls it
   standard gravity; a comment in `mag3d/bh.py` counts µ0 H twice.
5. Outside, without any effect: 21 places carry µ0, ε0 or the wave impedance of an older CODATA set.
6. 15 start values and examples have no source; most of them name no material.

Everything else agrees: the TEAM 13 table digit by digit, the magnet grades, the wall materials of ITU-R P.2040, both
Yagi antennas, the Chen 2020 battery set as far as the study uses it, the measured discharges, and the corrosion rates
and exponents of ISO 9223 and ISO 9224.

| Group | Numbers | ok | outside | unsafe | no source | not a material value |
|---|---|---|---|---|---|---|
| Steel of TEAM problem 13 (`mag3d/bh.py`) | 63 | 61 | 1 |  |  | 1 |
| Magnet grades and the magnet study | 25 | 18 |  |  | 1 | 6 |
| Start values of coils, cores and magnets | 26 | 3 |  |  | 12 | 11 |
| Constants of nature | 40 | 19 | 21 |  |  |  |
| Electrical conductivity | 11 | 7 | 2 | 1 |  | 1 |
| Full wave and RF cavity, start values | 5 |  | 1 |  |  | 4 |
| Wall materials for radio waves | 65 | 63 |  |  |  | 2 |
| Antennas | 33 | 22 |  |  | 1 | 10 |
| Battery | 163 | 151 | 2 |  |  | 10 |
| Corrosion in air | 70 | 67 |  |  |  | 3 |
| Rotor | 20 | 11 |  |  |  | 9 |
| Combustion | 9 | 6 |  |  |  | 3 |
| Pendulum | 7 |  | 5 |  |  | 2 |
| Beam with the least material | 22 | 12 |  |  | 1 | 9 |

## How it was checked

- The program's numbers were read from the source files by a script; the reference values were typed by hand from the
  sources that were opened. The script then compared the two and looked up the lines.
- There are 321 different quotations. A second script found 238 of them in the downloaded text or data of their source
  (124 word for word, 114 by all their numbers). The other 83 stand in tables that are pictures (25 of them are the
  points of TEAM 13), on pages that were read online, or in raw measurement files that a script read; they were compared
  with the page or the data directly.
- Where text extraction scrambles a table (TEAM 13, the magnet tables, the parameter tables of the battery papers, the
  steel tables), the page was read as a picture.
- Order of the sources: standards and national laboratories, manufacturers, papers, distributors and collections. Sites
  that refuse automated reading were not used. The two ISO standards were read in the free previews of a standards
  distributor, which contain the tables quoted here.
- A name without a grade ("aluminium", "graphite") was compared with the pure metal and with common grades. It counts as
  outside when the grades differ by more than the limit and the program does not say which one is meant.

Limits, fixed before the check:

| Kind of number | Limit |
|---|---|
| electrical conductivity | 3 % |
| magnet data, B-H tables | the printed digits of the source |
| corrosion rates and exponents, battery parameters, antenna tables, wall materials | the printed digits of the source, condition named |
| constants of nature | all digits given (CODATA) |
| elastic modulus | 3 % |
| Poisson's ratio | 0.02 |
| density | 1 % |
| flame data | 2 % (no limit is fixed for them; the one of fluid properties was taken) |
| limits of a maker (current, temperature) | not above the maker's own number |

## What does not agree

### 1. Copper's conductivity under a steel part (unsafe)

`solverstudio/modules/structural/model.py:223` has `sigma: float = 5.8e7`. A new study takes AISI 1020 steel. Its
thermal conductivity, expansion and heat capacity come from the material library; the library has no electrical
conductivity, so the study keeps 5.8e7 S/m. The study tree shows the number under the steel part without a remark, and
choosing another material does not change it. The hint in the panel "Electrical properties" says that 5.8e7 is copper,
but it has no number for plain steel.

| Source | Value | Conductivity |
|---|---|---|
| S235JR at 20 °C, the data sheet the library already uses as a stand-in for AISI 1020 [16] | 0.15 Ω·mm²/m | 6.67e6 S/m |
| plain steel plate A3 of TEAM problem 21 [3] | | 6.484e6 S/m |
| for comparison: pure (electrolytic) iron at 293 K [20] | 10.1 µΩ·cm | 9.90e6 S/m |
| for comparison: standard annealed copper at 20 °C [6] | 0.017241 Ω·mm²/m | 5.80e7 S/m |

- With a given current, the resistance and the Joule heat of the steel part come out about 9 times too low. The part
  looks cooler than it is.
- With a given voltage, the heat comes out about 9 times too high.
- The number goes to every electric and Joule-heating run (`structural/solvers.py`, `mp_elmer.py`, `mp_skfem.py`), so
  the solvers agree with each other on the wrong answer.

Proposal: give the library a sourced conductivity for each material and copy it into the study like the thermal data;
for AISI 1020 6.67e6 S/m (thyssenkrupp S235JR, 0.15 Ω·mm²/m at 20 °C). Where none is known, leave the field empty and
refuse to run. Until then, write at the field and in the tree: "5.8e7 S/m is copper at 20 °C (NBS Handbook 100); it does
not follow the material".

### 2. The battery's temperature limit (outside)

Two texts say that the maker of the LG M50 cell allows 60 °C: `solverstudio/modules/systems/domains.py:177` and
`solverstudio/gui/param_domains.py:691`. They name no source. LG Chem's two data sheets for this cell say:

| Sheet | Text | Highest temperature in discharge |
|---|---|---|
| 2017-09-22, item 2.7 [45] | "Operating Temperature ... Discharge -20~55℃" | 55 °C |
| 2017-09-22, item 4.2.9 [45] | "25 ~ 55℃ 1.5C (7,275mA)", no current above it | 55 °C |
| 2017-09-22, item 5.1, handling rules [45] | "Battery must be discharged at operating temperature range -20 ~ 60oC." | 60 °C |
| 2016-08-23, item 2.9 [44] | "45 ~ 60℃ 1.5C(7,275mA)" | 60 °C |

The maker adds to item 2.7: "This condition does not affect the safety, but it is only possible to drive (charge and
discharge) and does not guarantee cycle performance." So 60 °C is the maker's highest number, not its latest operating
limit. The published tests that the program quotes reached 52 to 58 °C on the surface at 1.5C to 2C, so the 5 K decide
whether such a discharge is inside the operating range.

Proposal: "LG Chem gives 55 °C as the highest operating temperature in discharge (INR21700 M50, 2017-09-22, item 2.7);
its handling rules allow 60 °C". If only one number is shown, take 55 °C. The current limit of 7.275 A
(`solverstudio/modules/systems/domains.py:144`) is the same in both sheets and agrees.

### 3. Hints without a grade (outside)

The help text of the electric load dialog gives four conductivities.

| Hint | Sources | Result |
|---|---|---|
| copper 5.8e7 | 5.8001e7 [6]; 5.8e7 [9] | agrees |
| stainless 1.4e6 | 1.389e6 [11]; 1.37e6 [12] (both grade 304) | agrees |
| aluminium 3.5e7 | pure 3.774e7 [8]; electrical grade EC-H19 3.538e7 [7]; 6061-T6 2.494e7 (43 % IACS) [10] | right for electrical grade only; +40 % for 6061-T6 |
| graphite ~1e5 | AXM-5Q1 6.9e4 [13]; IG-70 1.0e5 [14]; R4550 7.7e4 [15] | the maker's grades span 5.6e4 to 1.1e5 |

Proposal: "aluminium 3.5e7 (electrical grade 1350; 6061-T6: 2.5e7)" and "graphite 5.6e4 to 1.1e5, depending on the
grade".

### 4. Small ones (outside)

- `solverstudio/modules/fullwave/fullwave.py:252`: the text of a coaxial port computes its impedance with 60 Ω. The wave
  impedance of vacuum over 2π is 59.958 Ω [4]: 0.07 % too much, in the text only. The solvers use the exact number.
- `solverstudio/modules/mag3d/bh.py:108`: the comment "(48,866 A/m, 2.22 T + mu0 H)". At this field strength B itself is
  2.22 T, and µ0 H (0.06 T) is part of it. The code is right.
- Gravity 9.81 m/s² in the pendulum study (`solverstudio/modules/systems/domains.py:333`,
  `solverstudio/modules/systems/domains.py:340`, `solverstudio/modules/systems/domains.py:359`,
  `solverstudio/gui/param_domains.py:817`, `solverstudio/gui/param_domains.py:818`). The window calls it "Standard
  gravity"; that is 9.80665 m/s² exactly [4], and other studies of the program use it. The period comes out 0.017 % too
  short.

### 5. Constants of nature in three generations (outside, no effect)

21 places have 4π·1e-7 or the values of CODATA 2018 [5] for µ0, ε0 and the wave impedance. The current values are CODATA
2022 [4]: µ0 = 1.256 637 061 27e-6 N/A², ε0 = 8.854 187 8188e-12 F/m, 376.730 313 412 Ω. The differences are below 1e-9
and change no result. Files: `antenna/fdtd1d.py`, `antenna/hallen.py`, `antenna/meep_dipole.py`,
`antenna/meep_monopole.py`, `antenna/meep_wall.py`, `mag3d/bh.py`, `mag3d/exact.py`, `magnetics/fenicsx_axi.py`,
`magnetics/getdp_axi.py`, `magnetics/pm_fem.py`, `magnetics/skfem_axi.py`, `solverstudio/gui/fullwave_ws.py`,
`structural/model.py`, `structural/piezo.py`, `systems/domains.py`. Proposal: take all of them from one place that names
CODATA 2022, as `fullwave/fw_core.py` does.

## Numbers without a source

| Number | Where | Remark |
|---|---|---|
| relative permeability 1000 of a new magnetic body | `solverstudio/gui/mag3d_ws.py:128` | names no material; annealed iron of 99.8 % purity has 150 (initial) to 5000 (maximum) [21] |
| relative permeability 1000 of the coil's core | `solverstudio/modules/systems/domains.py:1536` | the same |
| relative permeability 2000 of the core of a magnetic circuit | `solverstudio/modules/structural/model.py:138` | the same |
| remanence 1.2 T of a new magnet | `solverstudio/gui/mag3d_ws.py:148` | names no magnet; close to N35 (1.21 T typical) [24] |
| remanence 1.2 T of the user's own magnet | `solverstudio/gui/param_domains.py:2628` | the same |
| grey example of a B-H table: 100 A/m 0.5 T, 300 A/m 1.0 T, 1000 A/m 1.4 T, 10000 A/m 1.8 T | `solverstudio/gui/mag3d_ws.py:140` | 8 numbers; names no steel. The TEAM 13 steel has 0.03 T at 100 A/m, not 0.5 T [1] |
| driven element of the three-element Yagi, 0.47 wavelengths | `solverstudio/modules/systems/domains.py:652` | the report [37] gives no length; the program says that this is its own choice |
| allowable stress 150 MPa of the beam study | `solverstudio/modules/systems/domains.py:1468` | names no alloy; the field's tip says 'yield strength divided by your safety factor' |

Proposal: start from a named material (a grade of the magnet list, the TEAM 13 steel), or write "example" at the field.

## What agrees

### Steel of TEAM problem 13

All 27 points of the table, the constants a = -2.381e-10, b = 2.327e-5 and c = 1.590 of Eq. (1), Ms = 2.16 T and the
limits 1.8 T and 2.22 T equal the official problem statement [1] digit by digit. NGSolve's published solution [2] uses
the same points. B in T / H in A/m:

0 / 0, 0.0025 / 16, 0.005 / 30, 0.0125 / 54, 0.025 / 93, 0.05 / 143, 0.1 / 191, 0.2 / 210, 0.3 / 222, 0.4 / 233, 0.5 /
247, 0.6 / 258, 0.7 / 272, 0.8 / 289, 0.9 / 313, 1 / 342, 1.1 / 377, 1.2 / 433, 1.3 / 509, 1.4 / 648, 1.5 / 933, 1.55 /
1228, 1.6 / 1934, 1.65 / 2913, 1.7 / 4993, 1.75 / 7189, 1.8 / 9423.

### Magnet grades

Remanence at room temperature. The program names the kind of value (nominal, typical) for five grades; for ferrite C5
and C8 and for the two AlNiCo grades it does not say that the value is typical.

| Grade | Program | Sources | Result |
|---|---|---|---|
| NdFeB N42 | 1.315 T | 1.315 [22]; 1.31 [30]; 1.33 [29] | ok |
| NdFeB N52 | 1.45 T | 1.45 [23]; 1.44 [29] | ok |
| SmCo5 (Recoma 20) | 0.9 T | 0.9 [25]; 0.9 [30] | ok |
| Sm2Co17 (Recoma 28) | 1.1 T | 1.1 [25]; 1.1 [30] | ok |
| Ferrite C5 / Y30 | 0.38 T | 0.38 [28]; 0.38 [30] | ok |
| Ferrite C8 / Y30H-1 | 0.385 T | 0.385 [28]; 0.385 [30] | ok |
| Ferrite Y35 | 0.44 T | 0.44 [28] | ok |
| AlNiCo 5 (cast) | 1.25 T | 1.25 [26]; 1.28 [30] | ok |
| AlNiCo 8B (cast) | 0.83 T | 0.83 [26]; 0.82 [30] | ok |

The quoted ranges (N52 up to 1.48 T, Y35 0.43 to 0.45 T, recoil permeability 1.02 to 1.09) and 10,000 gauss per tesla
agree too [23, 27, 28, 31]. The start value 1.05 of the recoil permeability in the 3-D magnetic study lies inside the
usual range of 1.035 to 1.06 [27].

### Constants of nature

The speed of light stands in 13 places and is exact in each. The full-wave module carries the CODATA 2022 values [4].
The neutron's rest energy (939.56542 MeV) agrees with CODATA 2022 to all digits given.

### Electrical conductivity

Copper 5.8e7 S/m: standard annealed copper has 5.800e7 S/m at 20 °C [6, 9]. It is the start value of the full-wave study
(walls, bodies, faces). The fields there name neither copper nor 20 °C; a hint would help. Copper's temperature
coefficient 0.00393 per K at 20 °C agrees [6].

There are no presets for circuit-board materials (ε_r, loss tangent), and the RF cavity study has perfectly conducting
walls: no number to check.

### Wall materials for radio waves

Relative permittivity a·f^b, conductivity c·f^d in S/m, f in GHz. All 60 numbers equal Table 3 of ITU-R P.2040-4 [32]
and the same table of P.2040-3 [33].

| Material | a | b | c | d | from GHz | to GHz |
|---|---|---|---|---|---|---|
| concrete | 5.24 | 0 | 0.0462 | 0.7822 | 1 | 100 |
| brick | 3.91 | 0 | 0.0238 | 0.16 | 1 | 40 |
| plasterboard | 2.73 | 0 | 0.0085 | 0.9395 | 1 | 100 |
| wood | 1.99 | 0 | 0.0047 | 1.0718 | 0.001 | 100 |
| glass | 6.31 | 0 | 0.0036 | 1.3394 | 0.1 | 100 |
| ceiling board | 1.48 | 0 | 0.0011 | 1.075 | 1 | 100 |
| chipboard | 2.58 | 0 | 0.0217 | 0.78 | 1 | 100 |
| plywood | 2.71 | 0 | 0.33 | 0 | 1 | 40 |
| marble | 7.074 | 0 | 0.0055 | 0.9262 | 1 | 60 |
| floorboard | 3.66 | 0 | 0.0044 | 1.3515 | 50 | 100 |

The comparison with a measured concrete slab (16 dB mean, 2.5 dB standard deviation, 10 cm at 3.5 GHz) quotes Report
P.2346 [34] rightly. The 10.4 dB of the generic properties is right as well (own calculation 10.36 dB).

### Antennas

- Yagi with 5 elements: spacing 0.15, reflector 0.505, driven element 0.476, directors 0.456 wavelengths, radius 0.0025
  wavelengths: equal to the row of Stutzman and Thiele's table [35] and to the published NEC-2 model [36], whose result
  (9.31 dBi, 9.03 + j28.9 Ω) the program quotes rightly.
- Yagi with 3 elements: reflector 0.482, director 0.424, spacing 0.2 wavelengths, radius 0.00425 wavelengths, measured
  gain 7.1 dB over a dipole within 0.5 dB: equal to NBS Technical Note 688 [37].

### Battery

The study uses PyBaMM's set "Chen2020" of an LG M50 cell. Its numbers were compared with the paper [38] and, where
possible, with a second print of the same set: the parameter tables of O'Kane et al. [39] or the file of BattMo [40].
That finds typing errors; it is not a second measurement. The current collectors (4 numbers) are not used by the study.

| Parameter | Set | Sources | Result |
|---|---|---|---|
| Negative electrode thickness | 8.52e-5 m | 8.52e-5 [38]; 8.52e-5 [39] | ok |
| Separator thickness | 1.2e-5 m | 1.2e-5 [38]; 1.2e-5 [39] | ok |
| Positive electrode thickness | 7.56e-5 m | 7.56e-5 [38]; 7.56e-5 [39] | ok |
| Negative current collector thickness | 1.2e-5 m | 1.2e-5 [38] | ok |
| Positive current collector thickness | 1.6e-5 m | 1.6e-5 [38] | ok |
| Electrode height | 0.065 m | 0.065 [38]; 0.1027 m2 [39] | ok |
| Electrode width | 1.58 m | 1.58 [38]; 0.1027 m2 [39] | ok |
| Negative current collector conductivity | 5.8411e7 S/m | 5.8001e7 [6] | ok, +0.71 % |
| Positive current collector conductivity | 3.6914e7 S/m | 3.774e7 [8] | ok, -2.18 % |
| Nominal cell capacity | 5 Ah | 5 [38]; 5000 mAh [39] | ok |
| Negative electrode conductivity | 215 S/m | 215 [38]; 215 [39] | ok |
| Maximum concentration in negative electrode | 33133 mol/m3 | 33133 [38]; 33133 [39] | ok |
| Negative particle diffusivity | 3.3e-14 m2/s | 3.3e-14 [38]; 3.3e-14 [39] | ok |
| Negative electrode porosity | 0.25  | 0.25 [38]; 0.25 [39] | ok |
| Negative electrode active material volume fraction | 0.75  | 0.75 [38]; 0.75 [39] | ok |
| Negative particle radius | 5.86e-6 m | 5.86e-6 [38]; 5.86e-6 [39] | ok |
| Negative electrode Bruggeman coefficient (electrolyte) | 1.5  | 1.5 [38]; 1.5 [39] | ok |
| Negative electrode charge transfer coefficient | 0.5  | 0.5 [38]; 0.5 [39] | ok |
| Initial concentration in negative electrode | 29866 mol/m3 | 29866.1 [38]; 29866 [39] | ok |
| Positive electrode conductivity | 0.18 S/m | 0.18 [38]; 0.18 [39] | ok |
| Maximum concentration in positive electrode | 63104 mol/m3 | 63104 [38]; 63104 [39] | ok |
| Positive particle diffusivity | 4e-15 m2/s | 4e-15 [38]; 4e-15 [39] | ok |
| Positive electrode porosity | 0.335  | 0.335 [38]; 0.335 [39] | ok |
| Positive electrode active material volume fraction | 0.665  | 0.665 [38]; 0.665 [39] | ok |
| Positive particle radius | 5.22e-6 m | 5.22e-6 [38]; 5.22e-6 [39] | ok |
| Positive electrode Bruggeman coefficient (electrolyte) | 1.5  | 1.5 [38]; 1.5 [39] | ok |
| Positive electrode charge transfer coefficient | 0.5  | 0.5 [38]; 0.5 [39] | ok |
| Initial concentration in positive electrode | 17038 mol/m3 | 17038.1 [38]; 17038 [39] | ok |
| Separator porosity | 0.47  | 0.47 [38]; 0.47 [39] | ok |
| Separator Bruggeman coefficient (electrolyte) | 1.5  | 1.5 [38]; 1.5 [39] | ok |
| Initial concentration in electrolyte | 1000 mol/m3 | 1000 [38]; 1000 [39] | ok |
| Cation transference number | 0.2594  | 0.2594 [38]; 0.2594 [39] | ok |
| Thermodynamic factor | 1  | 1 [39] | ok |
| Lower voltage cut-off | 2.5 V | 2.5 [38]; 2.5 [39] | ok |
| Upper voltage cut-off | 4.2 V | 4.2 [38]; 4.2 [39] | ok |
| Open-circuit voltage at 0% SOC | 2.5 V | 2.5 [38]; 2.5 [39] | ok |
| Open-circuit voltage at 100% SOC | 4.2 V | 4.2 [38]; 4.2 [39] | ok |
| Reference temperature | 298.15 K | 298.15 [38] | ok |
| Ambient temperature | 298.15 K | 298.15 [38] | ok |
| Initial temperature | 298.15 K | 298.15 [38] | ok |
| reaction rate m_ref (negative electrode) | 6.48e-7 A/m2 (m3/mol)^1.5 | 6.48e-7 [38]; 6.716e-12 mol/(m2 s) (m3/mol)^1.5 [40] | ok |
| activation energy of the reaction (negative electrode) | 35000 J/mol | 35000 [38]; 35000 [39] | ok |
| reaction rate m_ref (positive electrode) | 3.42e-6 A/m2 (m3/mol)^1.5 | 3.42e-6 [38]; 3.545e-11 mol/(m2 s) (m3/mol)^1.5 [40] | ok |
| activation energy of the reaction (positive electrode) | 17800 J/mol | 17800 [38]; 17800 [39] | ok |
| ionic conductivity, coefficient 1 of 3 of the electrolyte | 0.1297 S/m | 0.1297 [39]; 0.1297 [40] | ok |
| ionic conductivity, coefficient 2 of 3 of the electrolyte | 2.51 S/m | 2.5108 [39]; 2.51 [40] | ok |
| ionic conductivity, coefficient 3 of 3 of the electrolyte | 3.329 S/m | 3.329 [39]; 3.329 [40] | ok |
| diffusivity, coefficient 1 of 3 of the electrolyte | 8.794e-11 m2/s | 8.794e-11 [39]; 8.794e-11 [40] | ok |
| diffusivity, coefficient 2 of 3 of the electrolyte | 3.972e-10 m2/s | 3.972e-10 [39]; 3.972e-10 [40] | ok |
| diffusivity, coefficient 3 of 3 of the electrolyte | 4.862e-10 m2/s | 4.862e-10 [39]; 4.862e-10 [40] | ok |

- The 23 coefficients of the two open-circuit potentials equal two independent implementations [42, 43]. The paper shows
  these equations as pictures only.
- The set is tuned: the maximum concentrations and the diffusion coefficients are not the measured values. Chen et al.
  chose them so that the model fits a 1C discharge (measured: 29583 and 51765 mol/m³, 1.74e-15 and 1.48e-15 m²/s). For
  C/2 and 1.5C the paper takes other diffusion coefficients of the negative electrode (1.3e-14 and 6.3e-14 m²/s); the
  set has the one of 1C at every rate.
- BattMo's file gives the two reaction rates divided by its Faraday constant [41]: 6.716e-12 · 96485 = 6.48e-7 and
  3.545e-11 · 96485 = 3.42e-6.
- Also in agreement: the cell's size (21.00 mm by 70.00 mm), its capacity of 5 Ah, 1C as 5 A, the 7.275 A at 5 to 60 °C
  [44], the 20 cells per layer and 10 per particle of Chen's own model [38], and 5.099 Ah between 0 and 100 % (own
  calculation from the set).
- Densities of the active materials for BattMo, 2260 and 4950 kg/m³: equal to the paper and to BattMo's own file [38,
  40].
- Voltage at rest: the full charge of the set lies at 4.181 V (own calculation from the set's equations: 4.1809 V). The
  16 real cells at 25 °C [46, 47] rested at 4.1723 to 4.1796 V two hours after a full charge, as the program says.

Measured discharges of new LG M50 cells at 25 °C, recomputed from the published raw data [46, 48] (lowest / mean /
highest); every number of the program's table agrees:

| Rate | Cells | Capacity [Ah] | Energy [Wh] | Hottest surface [°C] |
|---|---|---|---|---|
| 0.1C | 7 | 4.93 / 4.97 / 5.00 | 18.0 / 18.2 / 18.3 | 29 |
| 0.5C | 7 | 4.78 / 4.86 / 4.93 | 17.1 / 17.4 / 17.6 | 35 |
| 1C | 7 | 4.78 / 4.87 / 4.93 | 16.6 / 16.9 / 17.1 | 46 |
| 1.5C | 3 | 4.92 / 4.93 / 4.93 | 16.6 / 16.7 / 16.7 | 58 |
| 2C | 4 | 4.83 / 4.85 / 4.87 | 15.9 / 16.0 / 16.1 | 58 |

### Corrosion in air

First-year rates of ISO 9223:2012, Table 2 [49]. Second source: C1 to C5 [51], CX [52]; none for aluminium in CX. All
equal.

| Metal | C1 | C2 | C3 | C4 | C5 | CX |
|---|---|---|---|---|---|---|
| carbon steel [µm/a] | up to 1.3 | 1.3 to 25 | 25 to 50 | 50 to 80 | 80 to 200 | 200 to 700 |
| zinc [µm/a] | up to 0.1 | 0.1 to 0.7 | 0.7 to 2.1 | 2.1 to 4.2 | 4.2 to 8.4 | 8.4 to 25 |
| copper [µm/a] | up to 0.1 | 0.1 to 0.6 | 0.6 to 1.3 | 1.3 to 2.8 | 2.8 to 5.6 | 5.6 to 10 |
| aluminium [g/(m²·a)] | negligible (0) | up to 0.6 | 0.6 to 2 | 2 to 5 | 5 to 10 | over 10, no upper end |

Exponents of the loss over time, ISO 9224:2012, Table 2 [50] (B1 for the average, B2 for the cautious estimate). No
second open source was found; the standard's own rule "B2 = B1 + 2 standard deviations" holds for all four.

| Metal | B1 | B2 |
|---|---|---|
| steel | 0.523 | 0.575 |
| zinc | 0.813 | 0.873 |
| copper | 0.667 | 0.726 |
| aluminium | 0.728 | 0.807 |

The straight line after 20 years and the end at 100 years are the standard's [50]. The exponents quoted from field tests
(0.26 to 0.76, mean 0.49 inland; 0.37 to 0.98, mean 0.73 near the sea) equal Alcantara et al. 2017, Table 6 [69]. The
program's example "3.4 times" (loss after 20 years with the exponent 0.98 instead of 0.575) is 3.36 by own calculation.
Aluminium's density of 2.70 g/cm³ agrees with 2.699 [54]. The example "85 µm" is the minimum mean zinc thickness of ISO
1461 for steel over 6 mm [53].

### Rotor, combustion, beam

| Number | Program | Sources | Result |
|---|---|---|---|
| steel shaft: elastic modulus | 200 GPa | 206 [55]; 199.95 [56]; 210 [57] | ok, -2.91 % |
| steel shaft: Poisson's ratio | 0.3  | 0.3 [57]; 0.3 [56] | ok |
| steel shaft: density | 7850 kg/m3 | 7850 [57]; 7870 [58] | ok |
| densest metal (check of the disk) | 22600 kg/m3 | 22570 [54] | ok, +0.13 % |
| air: nitrogen per oxygen | 3.76  | 3.76 [64] | ok, -0.05 % |
| methane and air: flame temperature | 2225.5 K | 2224.25 [66]; 2225.2 [65] | ok, +0.06 % |
| methane and air: flame speed | 0.38 m/s | 0.3792 [67]; 0.36 [68] | ok, +0.21 % |
| aluminium: elastic modulus | 70 GPa | 70.28 [60]; 68.9 [59] | ok, -0.40 % |
| aluminium: Poisson's ratio | 0.33  | 0.32 [59] | ok, +0.01 absolute |
| steel: elastic modulus (text) | 210 GPa | 210 [57]; 206 [55] | ok, 0 % (+1.94 % against NIST) |
| steel: Poisson's ratio (text) | 0.3  | 0.3 [57] | ok |
| sideways buckling of a cantilever: coefficient | 4.013  | 4.013 [61] | ok |

- Steel has 200 GPa in the rotor study and 210 GPa in the text of the beam study. Both are values of design codes (AISC,
  Eurocode 3); measured structural steels have 206 GPa [55]. Both lie within 3 % of it.
- The flame speed is the value of GRI-Mech 3.0, the mechanism the program itself computes with, so it is no independent
  check. Measurements lie 5 to 7 % lower [67, 68]. The program should name the source of both flame numbers; the comment
  says only "literature values".
- The shear coefficient of a round shaft (Cowper) equals the formula printed in a shaft program's manual [17]. For
  Poisson's ratio 0 it is also exactly an independent solution of the elasticity problem [18]. A lecture [19] prints it
  with a square missing.
- The torsion constant and the shear factor 6/5 of a rectangle agree with their sources, but these are only Wikipedia
  pages [62, 63]. The load on the top edge of the beam has the sign of Virgin and Harvey's Eq. (2) [61].

## Numbers that are no material values

71 objects are geometry, loads, start values or settings of the numerical method (lengths, ampere-turns, frequencies,
segments, time steps). They are in the JSON file with the verdict "not a material value". One of them needs a run to be
checked: `BATT_SHORT` (`solverstudio/modules/systems/domains.py:153`) says how much less than the calculation the
weakest real cell gave.

## Not checked

- The two equations of the open-circuit potentials in the paper itself (pictures that could not be read); two
  implementations were read instead.
- The radiation tables of `systems/domains.py` (attenuation, buildup, cross sections, densities) and the constants of
  `radiation/`: another part of this check.
- The presets of `structural/piezo.py` and of the electronics module.
- Water's density of 1000 kg/m³ in the window of the water study (`solverstudio/gui/param_domains.py`): the part of this
  check on fluids.
- Entries of PyBaMM's set that this study does not use (ageing, thermal data, densities), and the constants inside the
  solver packages.
- Whether the solvers use the numbers rightly: the benchmarks do that.
- Statements in comments about the program's own results.

## Sources

Read on 2026-12-25 or the day before.

1. Compumag, TEAM Problem 13 '3-D Non-Linear Magnetostatic Model' (official problem statement). <https://www.compumag.org/wp/wp-content/uploads/2018/06/problem13.pdf>
2. NGSolve, solution of TEAM problem 13 (published benchmark page). <https://ngsolve.github.io/TEAM-problems/TEAM-13/solution_of_team13_problem.html>
3. Compumag, TEAM Problem 21 Family v.2009, Table A5-2. <https://www.compumag.org/wp/wp-content/uploads/2018/06/problem-21-family-v-2009.pdf>
4. NIST, CODATA 2022 recommended values (complete listing). <https://physics.nist.gov/cuu/Constants/Table/allascii.txt>
5. NIST, CODATA 2018 recommended values (archived listing). <https://physics.nist.gov/cuu/Constants/ArchiveASCII/allascii_2018.txt>
6. NBS Handbook 100, Copper Wire Tables (1966), p. 2-3. <https://nvlpubs.nist.gov/nistpubs/Legacy/hb/nbshandbook100.pdf>
7. NBS Handbook 109, Aluminum Wire Tables (1972), Table 1, p. 5. <https://nvlpubs.nist.gov/nistpubs/Legacy/hb/nbshandbook109.pdf>
8. Desai, James, Ho, J. Phys. Chem. Ref. Data 13 (1984) 1131, electrical resistivity of aluminium. <https://srd.nist.gov/jpcrdreprint/1.555725.pdf>
9. Kemper, Cu-ETP data sheet. <https://www.kemper-group.com/media/de-at/content/04-produkte/walzprodukte/datenblaetter/cu-etp.pdf>
10. Kaiser Aluminum, alloy 6061 data sheet (copy on the site of a machining service). <https://www.protolabs.com/media/1021492/6061-t651-cnc.pdf>
11. ATI, 302 / 304 / 304L / 305 stainless steel technical data sheet. <https://www.atimaterials.com/Products/Documents/datasheets/stainless-specialty-steel/austenitic/ati_302_304_304l_305_tds_en1_v1.pdf>
12. Swiss Steel Group, data sheet 1.4301 (304). <https://www.swisssteel-group.com/content-media/documents/Data-Sheets/Stainless-Steel/Datenblatt_4301_UK.pdf>
13. NIST (NBS) SP 260-89, graphite AXM-5Q1 reference material. <https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nbsspecialpublication260-89.pdf>
14. Toyo Tanso, isotropic graphite, typical properties. <https://www.toyotanso.com/Products/Special_graphite/data.html>
15. SGL Carbon, SIGRAFINE R4550 data sheet. <https://www.sglgroup.com/data/pdf/SGL-Datasheet-SIGRAFINE-R4550-EN.pdf>
16. thyssenkrupp Materials Services, material data sheet S235JR (1.0038), 11/2016, reference data on physical properties. <https://ucpcdn.thyssenkrupp.com/_legacy/UCPthyssenkruppBAMXFrance/assets.files/product_pdf/carbon_flat_steel_/plates_and_slabs_carbon_steel/s235jr_1_0038_11_2016_engl.pdf>
17. MESYS, manual of the shaft calculation, Shear deformations (the formulas are pictures, read as such). <https://www.mesys.ch/manual/shear_deformations.html>
18. Steinboeck, Kugi, Mang, Energy-consistent shear coefficients for beams with circular cross sections (post-print, TU Wien), Eq. (19). <https://www.acin.tuwien.ac.at/file/publications/cds/pre_post_print/steinboeck13b.pdf>
19. NPTEL (IIT Guwahati), rotor lectures, module 10, lecture 1, page 9, Eq. (10.11) and (10.20). <https://archive.nptel.ac.in/content/storage2/courses/112103024/module10/lec1/9.html>
20. NIST, SRM 8420 electrolytic iron. <https://tsapps.nist.gov/srmext/tables/206.1.pdf>
21. Georgia State University, HyperPhysics, magnetic properties of solids (after Young, University Physics). <http://hyperphysics.phy-astr.gsu.edu/hbase/Tables/magprop.html>
22. Arnold Magnetic Technologies, N42 data sheet. <https://www.arnoldmagnetics.com/wp-content/uploads/2017/11/N42-151021.pdf>
23. Arnold Magnetic Technologies, N52 data sheet. <https://www.arnoldmagnetics.com/wp-content/uploads/2017/11/N52-151021.pdf>
24. Arnold Magnetic Technologies, neodymium magnet catalogue. <https://www.arnoldmagnetics.com/wp-content/uploads/2017/10/Catalog-151021.pdf>
25. Arnold Magnetic Technologies, Recoma combined brochure (typical / minimum values). <https://www.arnoldmagnetics.com/wp-content/uploads/2017/10/Recoma-Combined-160301.pdf>
26. Arnold Magnetic Technologies, cast Alnico brochure, 'Magnetic and Physical Properties (Typical Values)'. <https://www.arnoldmagnetics.com/wp-content/uploads/2017/10/Cast-Alnico-Permanent-Magnet-Brochure-101117.pdf>
27. Arnold Magnetic Technologies, technical note on the hysteresis loop, p. 3. <https://www.arnoldmagnetics.com/wp-content/uploads/2017/10/FINAL_Tech-Library_Tech-Notes_Hysteresis-Loop.pdf>
28. Eclipse Magnetics, ferrite and ceramic magnets data sheet, 'Typical Values'. <https://www.eclipsemagnetics.com/site/assets/files/22199/eclipsemagnetics_ferrite_and_ceramic_datasheet.pdf>
29. Electron Energy Corporation, NdFeB data sheet. <https://www.electronenergy.com/hubfs/Electronenergy_December2018/Docs/EEC-NdFeB-Material-Sheet.pdf>
30. MMPA Standard 0100-00, Standard Specifications for Permanent Magnet Materials (typical values). <https://www.duramag.com/pdf/MMPA_0100-00.pdf>
31. NIST SP 811, Appendix B.8 (conversion factors). <https://www.nist.gov/pml/special-publication-811/nist-guide-si-appendix-b-conversion-factors/nist-guide-si-appendix-b8>
32. Recommendation ITU-R P.2040-4 (09/2025), Table 3. <https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.2040-4-202509-I!!PDF-E.pdf>
33. Recommendation ITU-R P.2040-3 (08/2023), Table 3. <https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.2040-3-202308-S!!PDF-E.pdf>
34. Report ITU-R P.2346-6, section 7.3, Table 15, p. 33. <https://www.itu.int/dms_pub/itu-r/opb/rep/R-REP-P.2346-6-2026-PDF-E.pdf>
35. Stutzman and Thiele, Antenna Theory and Design, Table 8.1, as printed in University of Utah ECE 5324, homework 3. <https://my.ece.utah.edu/~ece5324/typed_hw3.pdf>
36. University of Utah ECE 5324, NEC lecture, slides 30-34. <https://www.ece.utah.edu/~ece5324/necode.pdf>
37. P. P. Viezbicke, Yagi Antenna Design, NBS Technical Note 688 (1976), Table 1 and Fig. 9. <https://tf.nist.gov/general/pdf/451.pdf>
38. C.-H. Chen et al., J. Electrochem. Soc. 167 (2020) 080534. <https://iopscience.iop.org/article/10.1149/1945-7111/ab9050>
39. S. E. J. O'Kane et al., Phys. Chem. Chem. Phys. 24 (2022) 7909, supplementary tables S2 and S3 (arXiv copy). <https://arxiv.org/pdf/2112.02037>
40. BattMo.jl v0.2.10, parameter file chen_2020.json (SINTEF). <https://raw.githubusercontent.com/BattMoTeam/BattMo.jl/v0.2.10/src/input/defaults/cell_parameters/chen_2020.json>
41. BattMo.jl v0.2.10, physical_constants.jl. <https://raw.githubusercontent.com/BattMoTeam/BattMo.jl/v0.2.10/src/utils/physical_constants.jl>
42. BATMODS-lite, class GraphiteSiOx (source page). <https://batmods-lite.readthedocs.io/en/latest/_modules/bmlite/materials/_graphite_SiOx.html>
43. BATMODS-lite, class NMC811 (source page). <https://batmods-lite.readthedocs.io/en/latest/_modules/bmlite/materials/_nmc_811.html>
44. LG Chem, Product Specification INR21700 M50 18.20Wh, LRB-PS-CY18.2Wh-M50, 2016-08-23, tentative (on the site of a battery-pack maker). <https://www.dnkpower.com/wp-content/uploads/2019/02/LG-INR21700-M50-Datasheet.pdf>
45. LG Chem, Product Specification INR21700 M50 18.2Wh, LRB-PS-CY18.2Wh-M50, 2017-09-22, tentative (on the site of a distributor). <https://asset.conrad.com/media10/add/160267/c1/-/en/002114679DS01/datenblatt-2114679-lg-chem-inr21700-50t-spezial-akku-21700-flat-top-li-ion-36-v-5000-mah.pdf>
46. Data of F. Brosa Planella, M. Sheikh, W. D. Widanage, Electrochim. Acta 388 (2021) 138524, folder data/25degC. <https://github.com/brosaplanella/TEC-reduced-model/tree/978f8c38005892d98f1204b71422f6ff64c32acd/data/25degC>
47. F. Brosa Planella, M. Sheikh, W. D. Widanage, arXiv 2011.01611 (Electrochim. Acta 388 (2021) 138524). <https://arxiv.org/pdf/2011.01611>
48. Zenodo record 4032561, experimental data of Chen et al. 2020. <https://doi.org/10.5281/zenodo.4032561>
49. ISO 9223:2012, Table 2 (official preview, p. 4). <https://cdn.standards.iteh.ai/samples/53499/e1f1aefb0a5446ac8308e3ddfce1db8b/ISO-9223-2012.pdf>
50. ISO 9224:2012, Table 2 (official preview, p. 5). <https://cdn.standards.iteh.ai/samples/53500/48d0ad5886f74a05a0d0faf4a71da09e/ISO-9224-2012.pdf>
51. Zinkinfo Benelux, technical information sheet 10 (table after EN ISO 9223). <https://www.zinkinfobenelux.com/en/technical-info-sheet-10/>
52. Metals 9 (2019) 1105, Table 7 (after ISO 9223). <https://mdpi-res.com/d_attachment/metals/metals-09-01105/article_deploy/metals-09-01105.pdf?version=1571139891>
53. Galvanizers Association (UK), EN ISO 1461 coating thickness table. <https://galvanizing.org.uk/galvanizing-standards/iso-1461/>
54. NIST, X-ray mass attenuation coefficients, Table 1 (material constants of the elements). <https://physics.nist.gov/PhysRefData/XrayMassCoef/tab1.html>
55. NIST Technical Note 1907, temperature-dependent material modelling for structural steels, Table 2-2. <https://nvlpubs.nist.gov/nistpubs/TechnicalNotes/NIST.TN.1907.pdf>
56. Bentley RAM Structural System help, steel properties of the design codes. <https://docs.bentley.com/LiveContent/web/RAM%20Structural%20System%20Help-v4/en/GUID-DDD9D196-DA44-42FC-9E87-9AE9DC359EFF.html>
57. Eurocode 3 table of design properties (after EN 1993-1-1). <https://eurocodeapplied.com/design/en1993/steel-design-properties>
58. AZoM, AISI 1020 low carbon steel. <https://www.azom.com/article.aspx?ArticleID=9145>
59. R. L. Templin, E. C. Hartmann, The Elastic Constants for Wrought Aluminum Alloys, NACA TN 966 (1945), Table I. <https://ntrs.nasa.gov/api/citations/19930084667/downloads/19930084667.pdf>
60. NIST, cryogenic material properties, 6061-T6 aluminium. <https://trc.nist.gov/cryogenics/materials/6061%20Aluminum/6061_T6Aluminum_rev.htm>
61. L. N. Virgin, P. S. Harvey Jr., Engineering Structures 280 (2023) 115682, eq. (1). <https://par.nsf.gov/servlets/purl/10410704>
62. Wikipedia, Torsion constant (after Young and Budynas, Roark's Formulas). <https://en.wikipedia.org/wiki/Torsion_constant>
63. Wikipedia, Timoshenko-Ehrenfest beam theory. <https://en.wikipedia.org/wiki/Timoshenko%E2%80%93Ehrenfest_beam_theory>
64. Ohio University, Engineering Thermodynamics, chapter 11 (combustion). <https://people.ohio.edu/urieli/thermo/Applied/Chapt.7_11/Chapter11.html>
65. Cantera documentation, example 'Adiabatic flame temperature including solid carbon formation'. <https://cantera.org/stable/examples/python/thermo/adiabatic.html>
66. O. A. Marzouk, adiabatic flame temperatures with NASA CEARUN and GRI-Mech 3.0, Table VII (arXiv 2503.11826). <https://arxiv.org/pdf/2503.11826>
67. GRI-Mech 3.0, optimisation target F1 (laminar flame speed). <http://combustion.berkeley.edu/gri-mech/version30/targets30/f1.html>
68. Energies 15 (2022) 5058, measured laminar burning velocities of methane / air. <https://www.mdpi.com/1996-1073/15/14/5058>
69. J. Alcantara et al., Marine Atmospheric Corrosion of Carbon Steel: A Review, Materials 10 (2017) 406, Table 6 (Europe PMC full text). <https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5506973/fullTextXML>
