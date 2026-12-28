# pycalphad, OpenCALPHAD and DAMASK: take them or not? (research, source-checked)

Compiled 2026-12-25 for docs/PLAN_2026-12-24.md. Research only: nothing was installed, built or run. My own numbers come
from small Python scripts that ran for a few seconds.

pycalphad and OpenCALPHAD calculate which phases an alloy has at each temperature, and so where it starts and stops
melting. DAMASK calculates how the crystal grains of a metal deform.

**Overview**

- **pycalphad 0.12.1**: take now; may ship inside the program (MIT); Windows yes; 64.6 MB.
- **OpenCALPHAD 6.139**: take later; separate program only (GPL); Windows own build (old one ready); about 7.6 MB.
- **DAMASK 3.1.0**: do not take; separate program only (AGPL); Windows no; 75 MB packed, plus a Linux system.
- **Equilipy 0.3.3**: take now; may ship inside the program (BSD-3-Clause); Windows yes; 250 MB.

Equilipy is not on the list of tools. I added it because pycalphad needs a second solver. By the house rule both become
optional downloads.

**Four results that change the plan**

1. **The second solver should be Equilipy, not OpenCALPHAD.** pycalphad and OpenCALPHAD use the same published method
   (section 5). Equilipy, from Oak Ridge National Laboratory, uses another method and its own file reader, and has ready
   Windows packages (section 4).
2. The plan says "No ready Windows build found" for OpenCALPHAD. There is one, but it dates from July 2022
   (version 6.055). For DAMASK the plan is right.
3. **Crystal plasticity does not need DAMASK.** CalculiX 2.24, already in the pack, has a crystal model with slip
   systems. MFront 5.2.0, already in the plan as ready on Windows, is the natural second solver (section 3.1).
4. **The database is the weak point, not the solver.** Two solvers that agree prove that the file was solved correctly,
   not that the file is right. Only a few databases may be used at all, and most of those need a cleaning step before a
   solver can read them (section 6).

**Rules used in this file**

- Every version, date, size, licence term and reference value was read from the URL next to it, opened on 2026-12-24 or
  2026-12-25. Text in "double quotes" is quoted as the source writes it, without its formatting marks and line breaks.
- My own calculations are marked **(my calc)**, with the formula or the method (section 10).
- What an opened source did not confirm is marked **NOT CONFIRMED**.
- Pass limits are fixed here, before any run, with their reason.
- Sizes of Python packages were added up from the file lists inside the packages on PyPI, read without installing them.
- x is a mole fraction. "Scheil" means freezing with no diffusion in the solid; "equilibrium" means full diffusion.
- Sources that could not be read are listed in section 10.

---

## 1. pycalphad

### 1.1 Verdict

**Take now.** It is small, its licence is simple, Windows packages are ready, and there are exact test cases that need
no database licence (section 1.9).

- **Condition:** every result also needs Equilipy (section 4). Alone, pycalphad is one solver, and by the house rule its
  result could not be called verified.
- **Limit for now:** start with light alloys and solders. The present solver is weak and hungry for memory with steels
  (section 1.10). Offer steels after the release that contains pull request #805 (section 1.11).

### 1.2 Version and upkeep

- 0.12.1 of 2026-12-15; before it 0.12.0 of 2026-11-10 and 0.11.2 of 2026-06-05.
  https://github.com/pycalphad/pycalphad/releases
- Last commit 7999d059e9 of 2026-12-20. https://github.com/pycalphad/pycalphad/commits/develop
- Authors in the project file: Richard Otis and Brandon Bocklund.
  https://raw.githubusercontent.com/pycalphad/pycalphad/develop/pyproject.toml
- Freezing curves come from a small package of the same project: `scheil` 0.3.0 of 2025-11-03, last commit 2026-10-26.
  https://pypi.org/pypi/scheil/json and https://github.com/pycalphad/scheil

### 1.3 Licence

- pycalphad: "The MIT License (MIT)", copyright Richard Otis, Zi-Kui Liu, Brandon Bocklund, California Institute of
  Technology, Materials Genome Foundation and David Walz.
  https://raw.githubusercontent.com/pycalphad/pycalphad/develop/LICENSE.txt
- `scheil`: MIT (PyPI entry above).
- The Windows package carries one foreign part, Microsoft's runtime `msvcp140` (575,056 bytes). No MKL, MPI, METIS or
  similar.
- What it needs: symengine (MIT; its Windows package carries FLINT, GMP, MPC and MPFR, with their notices inside its
  licence file), xarray (Apache-2.0), tinydb (MIT), runtype (MIT). Licences from the PyPI entries.
- **Follows: may ship inside a GPL-3.0 program.** The parts inside symengine need lines in THIRD_PARTY_NOTICES.md.
- **Leave out the folder `pycalphad/tests`.** The Windows package contains it, with database files of the Japanese
  institute NIMS: `alzn_mey.tdb`, `Al-Mg_Zhong.tdb`, `cumg.tdb`, `nbre_liu.tdb` and `pbsn.tdb` are headed
  "Copyright (C) NIMS". NIMS forbids passing its files on without written permission (section 6). Whether pycalphad has
  that permission is NOT CONFIRMED.

### 1.4 Windows

- Ready on PyPI: `pycalphad-0.12.1-cp312-cp312-win_amd64.whl`, 1,450,067 bytes, 2026-12-15. Also for Python 3.11, 3.13,
  3.14 and 3.15. https://pypi.org/pypi/pycalphad/json
- Ready on conda-forge: `pycalphad-0.12.1-py312h0827de7_1.conda`, 1,280,263 bytes, 2026-12-16.
  https://api.anaconda.org/package/conda-forge/pycalphad
- The program's Python 3.12 fits. No graphics card is used. "PyCalphad does not support parallelization out of the box
  since version 0.8". https://raw.githubusercontent.com/pycalphad/pycalphad/develop/docs/reference/faq.rst

### 1.5 Size on disk

| Package | Download, bytes | On disk, bytes |
|---|---|---|
| pycalphad 0.12.1 | 1,450,067 | 4,848,303 |
| symengine 0.16.0 | 22,479,679 | 52,126,740 |
| xarray 2026.12.0 | 1,537,359 | 7,427,544 |
| runtype 0.5.3 | 31,944 | 102,883 |
| tinydb 4.9.0 | 25,731 | 80,280 |
| scheil 0.3.0 | 16,742 | 53,309 |
| **Sum (my calc)** | **25,541,522** | **64,639,059** |

- numpy, scipy, matplotlib, pandas, pint, pyparsing and typing_extensions are already in the program's Python.
- The package also asks for pytest, pytest-cov and setuptools_scm. None of its 67 modules outside the test folder
  imports them (I read their import lines), so they can be left out.

### 1.6 How it runs without a window

- A Python library, no command line. The program would call it in a child process, as it does with other solvers.
- Input: a database file and conditions. "It provides routines for reading Thermo-Calc TDB and ChemSage DAT files and
  for solving the multi-component, multi-phase Gibbs energy minimization problem."
  https://raw.githubusercontent.com/pycalphad/pycalphad/develop/README.rst
- No mesh. The unknowns are phase amounts and compositions, not fields in a part.
- Main call: `equilibrium(dbf, comps, phases, conditions, ...)`. It returns phase names, amounts, compositions, Gibbs
  energy and chemical potentials. `binplot` and `ternplot` draw phase diagrams.
- Freezing curve: `simulate_scheil_solidification(dbf, comps, phases, composition, start_temperature,
  step_temperature=1.0, ...)` of the `scheil` package.
- Progress and stopping: our child process calculates one temperature after another, prints a line for each, and can be
  ended by the program at any time.
- Exit code: that of our own child process. Errors are Python exceptions.
- Trap: an unknown argument only gives a warning ("The following equilibrium keyword arguments were passed, but
  unused"). A mistyped setting is therefore ignored. The child process must treat this warning as an error.
  https://raw.githubusercontent.com/pycalphad/pycalphad/develop/pycalphad/core/equilibrium.py

### 1.7 What it would add here

**A new study type**, for example "Alloy melting and freezing". Nothing in the program does this today: no study in
solverstudio/core/solver_table.py or in CATALOG of solverstudio/gui/main.py deals with phases of an alloy.

It would later improve two present studies. Manufacturing (casting, welding, additive) and the melting option of Thermal
are solved by scikit-fem and FEniCSx. Both take melting data from a table (solverstudio/core/materials.py:157) and both
have the same two weak points:

- **Weak data.** Aluminium 3004 rests on "secondary sources only", 17-4PH on "distributors", and all four aluminium
  alloys use the latent heat of pure aluminium (materials.py:193).
- **A made-up freezing curve.** The liquid share is a smooth step x^2 (3 - 2 x) between solidus and liquidus
  (manufacturing/heat_skfem.py:7, manufacturing/heat_fenicsx.py:143). Real alloys freeze differently. Aluminium with 7
  mass % silicon freezes about half of its metal at one temperature, 577 degC: 52 % by Scheil, 50 % at equilibrium (my
  calc, COST 507 data). A smooth step cannot show that.

### 1.8 Second solver or exact solution for every output

| Output | First solver | Second solver | Exact or published reference |
|---|---|---|---|
| solidus, liquidus, reaction temperatures | pycalphad | Equilipy, later OpenCALPHAD | M1 exact; M2, M3 published |
| phase amounts and compositions at one temperature | pycalphad | Equilipy | M1 exact |
| freezing curve (Scheil) | `scheil` or an own loop on pycalphad | Equilipy `scheil_cooling` | M1 exact |
| heat content, latent heat | pycalphad (`HM`) | Equilipy (`H`) | M1 exact |
| picture of a two-element phase diagram | pycalphad mapping | Equilipy on a grid of points | M2, M3 published |

`scheil` is built on pycalphad, so the two do not count as independent of each other.

### 1.9 Benchmarks, fixed before any run

The same four tests apply to Equilipy and OpenCALPHAD.

#### M1. Ideal three-element system of S.-L. Chen et al. (exact)

Source of the data: Journal of Phase Equilibria and Diffusion 30 (2009) 429-434, as written in
https://raw.githubusercontent.com/pycalphad/scheil/master/tests/databases/sl_chen.tdb (MIT). The published values are
those quoted in the test file next to it, `test_chen2009.py`. The paper itself was not opened.

Complete data: elements A, B, C; phases liquid, alpha, beta, all ideal. Entropy of fusion 10 J/(mol K) for all.
Melting points: alpha A 1000 K, B 400 K, C 110 K; beta A 750 K, B 600 K, C 950 K. G(liquid, i) = 0 and
G(solid, i) = -10 Tm_i + 10 T in J/mol.

Exact solution (my calc): K_i = x_i(solid)/x_i(liquid) = exp(10 (Tm_i - T) / (R T)). For two elements
x_B(liquid) = (1 - K_A) / (K_B - K_A). R = 8.3145 J/(mol K).

| Quantity | Exact (my calc) | Published |
|---|---|---|
| A-B, x_B = 0.5: liquidus | 768.0207 K | 768 K |
| liquid + alpha -> beta | 647.0578 K | 647 K |
| x_B there: liquid / alpha / beta | 0.71574 / 0.45219 / 0.65579 | - |
| state at 700 K, equilibrium: x_B liquid / x_B alpha / solid share | 0.62608 / 0.37392 / 0.50000 | - |
| heat content at 700 K, counted from the liquid | -3878.25 J/mol | - |
| Scheil liquid left at 700 K / 647.0578 K / 620 K | 0.58677 / 0.41504 / 0.01217 | - |
| Scheil end | 600 K, pure B | 600 K |
| A-C, x_C = 0.5: liquidus | 856.9942 K | 857 K |
| liquid -> alpha + beta | 820.1764 K | 820 K |
| x_C there: liquid / alpha / beta | 0.31802 / 0.11225 / 0.38471 | - |
| Scheil liquid left on reaching it | 0.07384 | - |
| A-B-C, x_B = 0.25, x_C = 0.10: liquidus | 830.5586 K | - |
| Scheil: alpha and beta freeze together from | 741.7318 K, liquid left 0.47014 | - |
| Scheil: alpha stops at | 683.8050 K, liquid left 0.03493 | 683.7 K |
| x_B / x_C of the liquid there | 0.58214 / 0.05951 | 0.583 / 0.059 |

Extra case for a phase that splits in two: one solution phase with interaction parameter L = 20000 J/mol. At 1000 K the
two halves have x = 0.169144 and 0.830856, from ln((1 - x)/x) = L (1 - 2x)/(R T) (my calc).

**Limits and reasons**

- Temperatures: +/-0.02 K. The search bracket is set to 0.01 K; published differences between codes reach 0.0052 K
  (section 5); different gas constants change these temperatures by at most 0.0003 K (my calc).
- Mole fractions and shares at a fixed temperature: +/-0.0001. pycalphad itself treats compositions closer than
  `COMP_DIFFERENCE_TOL = 1e-4` as the same phase.
  https://raw.githubusercontent.com/pycalphad/pycalphad/develop/pycalphad/core/constants.py
- Heat content: +/-1 J/mol. An error of 0.0001 in the solid share alone makes 0.78 J/mol (my calc: 0.0001 x 7756.5
  J/mol).
- Scheil liquid share: +/-0.0005 with steps of 0.1 K. A stepwise calculation is off by up to 0.00035 at 0.1 K steps and
  by up to 0.0034 at the usual 1 K steps (my calc). With 1 K steps this test must not be used.

#### M2. Solder alloys against the tables of NIST (published)

Database: `NIST-solder.tdb`, 19,312 bytes, "Last update: 04-Aug-2017".
https://www.metallurgy.nist.gov/phase/solder/NIST-solder.tdb. Reference: the reaction table on the page of each system,
https://www.metallurgy.nist.gov/phase/solder/ plus `pbsn.html`, `agcu.html`, `bisn.html`, `agsn.html`, `cusn.html`,
`bipb.html`, `agcusn.html`. Pressure 100,000 Pa.

I solved each reaction myself from the parameters in the file (my calc), to be sure that table and file belong together:

| Reaction | NIST, degC | my calc | NIST compositions, mass % (in the order of the reaction) |
|---|---|---|---|
| L -> (Pb) + (Sn) | 182.2 | 182.24 | Pb 37.87 / 81.09 / 3.41 |
| L -> (Ag) + (Cu) | 779.1 | 779.13 | Ag 71.59 / 91.73 / 7.47 |
| L -> (Bi) + (Sn) | 138.8 | 138.81 | Bi 56.97 / 99.89 / 21.01 |
| L + (Ag) -> zeta | 723.7 | 723.66 | Ag 77.30 / 87.42 / 85.76 |
| L + zeta -> Ag3Sn | 479.9 | 479.95 | Ag 48.79 / 74.39 / 73.17 |
| L -> Ag3Sn + (Sn) | 220.3 | 220.25 | Ag 3.73 / 73.17 / 0.07 |
| L + (Cu) -> beta | 796.0 | 795.96 | Cu 73.25 / 85.70 / 78.91 |
| L -> Cu6Sn5 + (Sn) | 226.8 | 226.84 | Cu 0.89 / 39.07 / 0.01 |
| L + (Pb) -> epsilon | 185.0 | 184.96 | Bi 36.07 / 23.27 / 27.94 |
| L -> epsilon + (Bi) | 125.9 | 125.91 | Bi 55.51 / 42.13 / 99.52 |
| L -> Ag3Sn + Cu6Sn5 + (Sn) | 215.9 | 215.93 | liquid Ag 3.73, Cu 0.85, Sn 95.42 |

**Limits and reasons:** +/-0.1 K (the table is rounded to 0.1 K, which is 0.05 K, plus the 0.01 K bracket) and +/-0.02
mass % (rounded to 0.01; the atomic masses in use differ by about 0.008 %, my calc).

**Do not use these rows** (found by my own calculation):

- Silver-lead. The page says 303.7 degC, the file gives 304.96 degC. The page credits another assessment than the file.
- L + Cu3Sn -> Cu6Sn5. The temperature is right (415.0 degC), but the printed liquid, 13.07 % Cu, is in atomic %; in
  mass % it is 7.45.
- gamma -> L + Cu3Sn. The printed gamma composition, 57.74 and 43.26, adds up to 101.00.

#### M3. Aluminium alloys against the COST 507 report (published)

Source: COST 507, volume 2, report EUR 18499 EN, July 1998. https://www.opencalphad.com/databases/CGNA18499ENC_001.pdf.
Its parameters are in the file `COST507.tdb` (296,347 bytes, inside https://www.opencalphad.com/databases/COST507.zip).
The file has typing errors that must be repaired first (section 6).

| Reaction | Report page | Report, K | my calc | Report x (liquid / fcc / compound) | my calc |
|---|---|---|---|---|---|
| Al-Cu: L -> fcc + theta | 32 | 820.7 | 820.74 | Cu .175 / .025 / .318 | .1748 / .0254 / .3175 |
| Al-Mg: L -> fcc + beta | 53 | 723.6 | 723.62 | Mg .363 / .166 / .389 | .3623 / .1658 / .3886 |
| Al-Si: L -> fcc + diamond | 80 | 850.1 | 850.15 | Si .122 / .016 / 1.000 | .1207 / .0149 / 1.000 |

**Limits and reasons:** +/-0.1 K (printed to 0.1 K) and +/-0.001 in x (printed to 0.001). For Al-Si use **only the
temperature**: the printed compositions do not follow from the parameters printed in the same report. For Al-Mg use page
53; page 47 holds an older assessment with 723.3 K.

#### M4. Measured melting points (checks the database, not the solver)

| Reaction | Measured, degC | Source | Database (my calc) | Difference |
|---|---|---|---|---|
| Al-Cu eutectic | 548.16 | BIPM | 547.59 (COST 507) | -0.57 K |
| Al-Si eutectic | 578.78 | BIPM | 577.00 (COST 507) | -1.78 K |
| Ag-Cu eutectic | 779.64 | BIPM | 779.13 (NIST) | -0.51 K |
| Sn-Ag-Cu eutectic | 217.2 +/- 0.2 | Moon et al. 2000 | 215.93 (NIST) | -1.27 K |

- BIPM: Guide to Secondary Thermometry, chapter on specialized fixed points above 0 degC, table 2; standard uncertainty
  0.005 K for Ag-Cu and 0.025 K for the others.
  https://www.bipm.org/utils/common/pdf/ITS-90/Specialized-FPs-above-0C.pdf
- Moon et al., Journal of Electronic Materials 29 (2000) 1122.
  https://www.metallurgy.nist.gov/phase/papers/JEM(Sn-Ag-Cu).pdf
- **Limit: +/-3 K. This limit is not blind:** I knew the differences when I set it. It only guards against a wrong file,
  a wrong unit or a missing phase. It must never be shown as proof that a solver is right.

### 1.10 Smallest useful first version

**Inputs:** alloy composition in mass %; one database from a fixed list; temperature range and step.

**Outputs:** solidus and liquidus; phase amounts over temperature as chart and table; composition of each phase;
freezing curve both by equilibrium and by Scheil; heat content over temperature and latent heat. Every report names the
database, its version and its licence notice.

**What must be refused**

- An element that the database does not contain, or a composition or temperature outside the limits printed in the file.
- Databases without a licence statement from our list. A user may load his own file, but the result then says "database
  not checked by SolverStudio".
- A Scheil run in which one solid splits into two of the same kind, until a test for that case exists.
- Questions about time: hardening, cooling rate, transformation diagrams. The study knows only the two limiting cases,
  full diffusion and none.
- A result where the two solvers differ by more than 0.1 K or 0.001 in a share. It is shown as "not verified", with both
  values.

**Parts of the work**

1. Optional download with both tools, without `pycalphad/tests`, and the licence lines.
2. Cleaning step for the database text (section 6). Both solvers get the same cleaned text, and the report lists every
   line that was removed or repaired. Mass % is turned into mole fractions once, in our code: pycalphad takes the
   atomic masses from the file, Equilipy from its own table.
3. Child process for pycalphad: input and output as JSON, one progress line per temperature.
4. The same for Equilipy.
5. Search for solidus and liquidus by halving the interval down to 0.01 K, the same for both.
6. Tests M1 to M4.
7. Window: composition table, database choice, charts.
8. Later, as its own step: hand the freezing curve to casting and welding. Both heat solvers then need a table in place
   of the smooth step, and new benchmarks.

**Run time and memory.** Not measured here, because this is research only. The project published figures for the
present solver ("develop") in https://github.com/pycalphad/pycalphad/pull/805:

| Calculation in one call | Temperatures or points | Time | Peak memory |
|---|---|---|---|
| Al-Zn | 3500 points | 0.64 s | 258 MB |
| COST 507, 5 elements | 60 temperatures | 0.73 s | 2,633 MB |
| IN718, MatCalc nickel file | 34 temperatures | 2.88 s | 8,903 MB |
| 316L, MatCalc steel file | 40 temperatures | 2.97 s | **10,687 MB**, and 4 points without a result |

- M1 to M4 have two or three elements. Reserve 1 GB and 10 minutes for the first run through the gate, then record the
  real values.
- For user alloys calculate **one temperature per call**. That this keeps the memory low is my expectation, NOT
  CONFIRMED: measure it with the first alloy of five or more elements.

### 1.11 Risks, traps, not confirmed

**The solver is about to be replaced.** Pull request #805 (open since 2026-12-15) says "Closes #279, #284, #438, #670,
#692, #695, #696, #746, #762, #766" and lists breaking changes. So fix the exact version in the download, and repeat all
tests when that release comes.

Open entries in https://github.com/pycalphad/pycalphad/issues:

- #746 (2026-10-16), "Convergence issues in regions of negative curvature": a copper-iron-carbon case "converges to
  incorrect solutions". Thermochimica gave the reference values. Equilipy uses Thermochimica's Gibbs energy code, which
  is a good reason to pair the two.
- #762 (2026-11-08), "Al-Ni tough ordering starting points": "below the invariants the current code misses L12 and
  computes metastable equilibria". This matters for nickel superalloys.
- #766 (2026-11-12), "Incorrect convergence of chemical potentials for poorly conditioned phase", also in 0.12.0.
- #279 (2020-09-23): a mole fraction of exactly 1.0 is not moved away from the limit. Use a pure-element path instead.

Other traps:

- `scheil`: a correction, "FIX: Fix fraction of solid when multiple solids are forming (#65)" of 2026-10-21, is newer
  than the last release. Release 0.3.0 may give wrong shares when two solids freeze together. An own loop on pycalphad
  is safer; M1 (A-B-C) tests exactly this.
- `scheil` 0.2.0 warned that "miscibility gaps _will_ give potentially meaningless results". Whether this still holds in
  0.3.0 is NOT CONFIRMED.
  https://raw.githubusercontent.com/pycalphad/scheil/master/CHANGES.rst
- pycalphad loads every installed module whose name begins with `pycalphad_`. The download folder must hold only our
  packages. https://raw.githubusercontent.com/pycalphad/pycalphad/develop/pycalphad/__init__.py
- COST 507 needs 0.12.1 or newer: "Define ``RTLNP`` for TDB files that use it without a definition, such as COST507".
  https://raw.githubusercontent.com/pycalphad/pycalphad/develop/CHANGES.rst

NOT CONFIRMED: run time and memory of our tests; whether pycalphad may pass on the NIMS files; that it runs without the
three test packages (read from the import lines, not run).

---

## 2. OpenCALPHAD

### 2.1 Verdict

**Take later**, as a third opinion for cases where pycalphad and Equilipy disagree. It is mature and has its own code,
but it uses the same method as pycalphad (section 5), the ready Windows program is four years old, and today's version
needs an own build. **Better second solver now: Equilipy** (section 4).

### 2.2 Version and upkeep

- Last release 6.139 of 2026-10-30: "This is the last update of version 6". It has no ready programs attached. The
  release before it, 6.0, is from 2020-04-17. https://github.com/sundmanbo/opencalphad/releases
- The source calls itself version 7.007.
  https://raw.githubusercontent.com/sundmanbo/opencalphad/master/src/models/gtp3.F90
- Last commit 57febfed2a of 2026-12-17, "Bug fix for reciprocal interaction parameters", by Bo Sundman.
- Team: Bo Sundman, Mauro Palumbo, Ursula R. Kattner, Suzana G. Fries. https://www.opencalphad.com/about.php

### 2.3 Licence

- GPL: "either version 2 of the License, or (at your option) any later version" (head of `gtp3.F90`, above). "Copyright
  2011-2026, Bo Sundman, France".
- Parts inside the program:
  - an extract of LAPACK and BLAS;
  - tinyfiledialogs, "zlib licence";
  - `getkey.c`, for which I saw no licence text;
  - MINPACK of the University of Chicago. Its third condition asks that the documentation carries "This product includes
    software developed by the University of Chicago, as Operator of Argonne National Laboratory." Whether that fits the
    GPL is NOT CONFIRMED.
- No MKL, MPI, METIS or similar. An own Windows build adds the GCC runtime libraries.
- **Follows: separate program only.** It may be passed on in its own folder, with its source and these notices. The GPL
  version would allow more; the MINPACK condition is the reason not to join it with our code.

### 2.4 Windows

- Ready: "Windows installation file: OC_Setup, last updated 17/7 2022", 5,155,868 bytes, version 6.055 (its source
  archive is `OC6055.zip`). https://www.opencalphad.com/downloads.php and
  https://www.opencalphad.com/downloads/OC_Setup.exe
- Not on conda-forge and not on PyPI.
- Own build: gfortran, gcc and g++ of MinGW; no outside library. Somebody has done it. Pull request #60 (open since
  2024-10-11) lists as tested "Windows with MSYS2 + MinGW-w64 (gcc version 14.2.0)", with CMake and Ninja.
  https://github.com/sundmanbo/opencalphad/pull/60
- No graphics card. It uses several processor cores through OpenMP.

### 2.5 Size on disk

- Ready installer: 5.2 MB packed; size after installation NOT CONFIRMED.
- Own build: about 7.6 MB (my estimate). This is the Linux program in the repository (2,817,272 bytes) plus the five GCC
  runtime libraries, 4,773,869 bytes as they stand inside Equilipy's Windows package. Drawing needs Gnuplot; we would
  not use it.

### 2.6 How it runs without a window

- Command line with one macro file: `oc7P case.OCM`. The source says "at present just a macro file name".
  https://raw.githubusercontent.com/sundmanbo/opencalphad/master/src/pmain1.F90
- A macro reads a database, sets conditions and calculates: `r t ./cost507R`, `set c t=1000 p=1e5 n=1 x(mg)=.02`, `c e`,
  `step`, `step scheil`, `map`. Examples: the folder `examples/macros` of the repository.
- Results: text lists; `list excell CSV` writes a table of a STEP calculation. No mesh.
- Settings that a run without a window needs: `set advanced no-macro-stop` and `set advanced open-popup-off Y`.
- **The exit code is useless.** The program ends with a Fortran `stop 'text'`, and gfortran then calls `exit (0)`.
  https://raw.githubusercontent.com/gcc-mirror/gcc/master/libgfortran/runtime/stop.c. Success must be read from the
  output. `debug stop_on_error` stops a macro at the first error.
- Stopping: end the process. Progress: read the printed steps.

### 2.7 What it would add here

A third solver with its own code for the study of section 1.10. No study of its own. It adds little as long as pycalphad
and Equilipy agree.

### 2.8 Second solver or exact solution for every output

As in section 1.8. OpenCALPHAD gives temperatures, phase amounts, compositions, Gibbs energy, heat content and Scheil
curves. Each has a partner in pycalphad and Equilipy and an exact value in M1.

### 2.9 Benchmarks

M1 to M4 of section 1.9 with the same limits, and one more:

**O1. Same answer twice.** Run each macro twice, each time in a new process. Both must agree to all printed digits.
Reason: the Makefile says "step1B fails run twice in a row persists even with only option -O0", so results may depend on
what ran before. https://raw.githubusercontent.com/sundmanbo/opencalphad/master/Makefile

### 2.10 Smallest useful first version

A runner only, no window: write the macro, start the program, read the CSV table, compare with the other two. Refuse any
run whose output lacks the expected table. Work: own build with source offer, macro writer, reader, tests M1 to M4 and
O1. Run time and memory: not measured.

### 2.11 Risks, traps, not confirmed

- Use a new process for every case (see O1).
- Closed issues that show where it was weak: #54 (Scheil runs that ask for more waiting time), #43 (error 4244 at a
  peritectic), #62 (difficult phase diagrams). https://github.com/sundmanbo/opencalphad/issues
- The keyboard code `getkey.c` was written for Unix (issue #40), so an own Windows build must replace it.
- The database extracts of SGTE in the repository have no licence statement. Do not ship them.
- NOT CONFIRMED: licence of `getkey.c`; whether MINPACK's condition fits the GPL; that version 7.007 builds with the
  compiler in our pack; run time.

---

## 3. DAMASK

### 3.1 Verdict and alternative

**Do not take.** The solver has no Windows version, and the program has worked hard to run without WSL
(docs/research_no_wsl.md). The study would also start from a grain structure, not from the user's CAD part, and DAMASK's
own collection has power-law parameters for only 12 materials (its folder `config/phase/mechanical/plastic`).
Look again if a Windows version of the solver appears.

**Better way to the same goal, on Windows:**

- **CalculiX 2.24**, already in the pack, has two crystal models with 12 octahedral and 6 cubic slip systems: "The
  Cailletaud single crystal model" and "The Cailletaud single crystal creep model" (sections 6.8.14 and 6.8.15 of
  http://www.dhondt.de/ccx_2.24.pdf). They cover small strains: "infinitesimal viscoplasticity". Read in the manual, not
  run.
- **MFront 5.2.0** lets us write the same law ourselves, including the slip systems.
  https://thelfer.github.io/tfel/web/singlecrystal.html. Its tool MTest solves one material point. Ready on Windows:
  `mfront-5.2.0-np2py312ha1c7772_0.conda`, 6,133,851 bytes, 2026-12-22.
  https://api.anaconda.org/package/conda-forge/mfront. Licence: "either the GPL or the CECILL-A licence".
- First exact test (my calc): CalculiX creep crystal with K = 1550, n = 3.89 (octahedral) and K = 980, n = 3.89 (cubic),
  the values of the manual's example; the units N, mm, s are my reading. Pulled along [001] at 0.001 per second the
  stress settles at 474.31 MPa = sqrt(6) K (0.001 sqrt(6)/8)^(1/n). Along [111] it is 320.19 MPa.
- Trap: the manual's example for the creep model prints "CONSTANTS=21" although the text asks for 7.

### 3.2 Version and upkeep

- 3.1.0, "Release date: Jul 9, 2026"; published on GitHub on 2026-08-19. Before it 3.0.2 of 2025-06-09.
  https://github.com/damask-multiphysics/DAMASK/releases
- Last commit 542fc771d3 of 2026-12-22. GitHub is a mirror; the main repository "requires registration".
- Maintained by the Max-Planck-Institut fuer Nachhaltige Materialien, Duesseldorf.

### 3.3 Licence

- AGPL-3.0-or-later: "either version 3 of the License, or (at your option) any later version".
  https://raw.githubusercontent.com/damask-multiphysics/DAMASK/master/LICENSE
- The Python tools (`damask` on PyPI) have the same licence.
- **A second problem is ParMETIS.** conda-forge's PETSc for Linux, which DAMASK's package needs, requires it. Its
  licence: "It can be freely used for educational and research purposes by non-profit institutions and US government
  agencies only. Other organizations are allowed to use ParMETIS only for evaluation purposes, and any further uses will
  require prior approval. The software may not be sold or redistributed without prior approval."
  https://raw.githubusercontent.com/KarypisLab/ParMETIS/main/LICENSE
- **Follows: separate program only.** We could not pass on that ready set of packages; a company could not even use it
  without asking. An own PETSc without ParMETIS would be needed. Section 8 gives the AGPL details.

### 3.4 Windows

- **The solver: no.** conda-forge has `damask-grid` and `damask-mesh` for Linux and macOS only. The recipe says "win: no
  PETSc => only python". No Windows file was ever uploaded.
  https://api.anaconda.org/package/conda-forge/damask-grid and
  https://raw.githubusercontent.com/damask-multiphysics/damask-feedstock/main/recipe/recipe.yaml
- **The Python tools: yes** (they prepare input and read results): `damask-3.1.0-py3-none-any.whl`, 139,720 bytes,
  2026-07-10. https://pypi.org/pypi/damask/json
- **Through WSL** the Linux packages should run. The project's website did not answer, so I read no statement of the
  project about it: NOT CONFIRMED. WSL needs an administrator and a restart once.
  https://learn.microsoft.com/en-us/windows/wsl/install
- **An own Windows build is not ready-made, and I know of nobody who has done it.** The tracker has no entry on Windows.
  State of the parts:

| DAMASK needs | Windows today |
|---|---|
| PETSc with Fortran, 3.22 to 3.26 (today's source) | conda-forge's Windows PETSc has no Fortran, HDF5 or FFTW. MSYS2 has 3.26.1 with Fortran and MPI, but with ParMETIS inside |
| HDF5 with Fortran and parallel writing | MSYS2 has 2.3.0 with Fortran; its build script does not switch parallel writing on |
| FFTW with MPI | MSYS2's build script does not switch MPI on |
| Unix functions (`pwd.h`, `SIGUSR1`, `getpwuid`) | not in MinGW; the C code must be changed |

  Sources: https://raw.githubusercontent.com/conda-forge/petsc-feedstock/main/recipe/build_win.sh,
  https://raw.githubusercontent.com/msys2/MINGW-packages/master/mingw-w64-petsc/PKGBUILD (same path for `hdf5`, `fftw`),
  `src/HDF5_utilities.f90`, `src/grid/spectral_utilities.f90` and `src/C_routines.c` of DAMASK.
- No graphics card is used. It runs in parallel with MPI and OpenMP.

### 3.5 Size on disk

- At least 75.2 MB packed (my sum): `damask-grid` 754,480 bytes, PETSc 24,979,616, HDF5 4,076,373, FFTW 2,246,610, hypre
  2,589,761, MUMPS 2,751,048, libfyaml 602,172, and 15 more libraries with 37,184,893. Small dependencies are not
  counted. Size after unpacking: NOT CONFIRMED.
- Or the ready container `damaskmultiphysics/damask-grid:latest`, 248,934,907 bytes packed, 2026-07-17.
  https://hub.docker.com/r/damaskmultiphysics/damask-grid
- Plus a Linux system in WSL (size NOT CONFIRMED).

### 3.6 How it runs without a window

- `damask_grid -g GEOMFILE -l LOADFILE -m MATERIALFILE [-n NUMERICSFILE] [-j JOBNAME] [-r INCREMENT]`.
  https://raw.githubusercontent.com/damask-multiphysics/DAMASK/master/man/damask_grid.1
- Grid solver: a box of equal cells in a VTK image file (`.vti`) with a field `material`. Mesh solver: `damask_mesh`
  reads "a Gmsh file (*.msh) with definitions of physical groups/tags". Loads and materials are YAML files.
- Results: `JOBNAME.hdf5`. Progress: `JOBNAME.sta`, one line per step with time, cutbacks, converged or not, iterations.
- Exit code: "Exit code 0 signals everything is fine. Exit code 1 signals an error". A run that cannot converge ends
  with an error. https://raw.githubusercontent.com/damask-multiphysics/DAMASK/master/src/IO.f90
- Stopping: the signal SIGINT ends it after the present step; SIGUSR1 writes results, SIGUSR2 a restart file.

### 3.7 What it would add here

A new study type, "Deformation of a grain structure". Nothing in the program does this. It adds little for a program
whose users bring CAD parts: the result is a stress-strain curve and a texture of a small piece of metal, not of the
part.

### 3.8 Second solver or exact solution for every output

| Output of DAMASK | Second solver on Windows | Exact or published reference |
|---|---|---|
| elastic stiffness of a grain structure | CalculiX, Kratos, FEniCSx, scikit-fem on the same cells | D1, D4 |
| stress-strain curve of one crystal | MFront with MTest | D2 |
| polycrystal with equal strain in all grains | own small code (D3 below) | D3 |
| polycrystal with real local fields, no hardening, small strain | CalculiX creep crystal: the same law | none |
| hardening polycrystal, large strain, texture, twinning, dislocation models, damage | **none** | none complete found |

The laws are the same in the fourth row when hardening is switched off: DAMASK's rate g0 (tau/xi)^n equals CalculiX's
(tau/K)^n with K = xi / g0^(1/n), and the cubic systems of CalculiX are silenced by a very large K. The last row holds
the reason why people use DAMASK, and there the house rule cannot be met.

### 3.9 Benchmarks, should DAMASK ever be taken

**D1. Layered material (exact).** A periodic box of 3 x 3 x 9 cells; 3 layers of phase 1 and 6 of phase 2, normal to z.
Phase 1: E = 200 GPa, nu = 0.30. Phase 2: E = 70 GPa, nu = 0.33. Strain 0.0001. In a layered material the strains in the
layer plane and the stresses across it are uniform; that gives (my calc):

- C11 154.5947, C12 68.2250, C13 61.4686, C33 130.4469, C44 33.7079, C66 43.1849 GPa;
- E_x = 113.3608 GPa, E_z = 96.5326 GPa, nu_xy = 0.312506, nu_zx = 0.275867.
- Limit: +/-0.1 %. The grid holds the exact solution (a small own Fourier calculation gave C33 to 14 digits). What is
  left is DAMASK's own tolerance: `eps_rel_P` 0.001 and `eps_rel_div(P)` 0.0005 by default.

**D2. One aluminium crystal pulled along [001] and [111] (exact).** DAMASK's own data, `phenopowerlaw_Al.yaml`: rate
7.5e-5 per second, n = 20, a = 5.4, xi_0 = 2.69 MPa, xi_inf = 67.5 MPa, h_0 = 281.5 MPa, interaction values 1, 1, 5.123,
0.574, 1.123, 1.123, 1. True strain rate 0.001 per second: the load file must give the velocity gradient `L`; with a
constant `F_dot` the stress would be 1.0 % too low at 0.20 (my calc). The crystal does not turn in these two directions,
so (my calc, checked by step-by-step integration):

xi = xi_inf {1 - [(1 - xi_0/xi_inf)^(1-a) + (a-1) h_0 H g/xi_inf]^(1/(1-a))} and
stress = (xi/m) (rate/(N m g0))^(1/n), with plastic strain e, g = e/(N m).
[001]: N = 8, m = 1/sqrt(6), H = 11.517. [111]: N = 6, m = 2/(3 sqrt(6)), H = 10.369.

| Plastic strain | 0.02 | 0.05 | 0.10 | 0.20 |
|---|---|---|---|---|
| [001]: xi, MPa | 12.640 | 19.376 | 25.013 | 30.529 |
| [001]: true stress, MPa | 33.218 | 50.919 | 65.733 | 80.231 |
| [111]: xi, MPa | 16.811 | 24.156 | 29.717 | 34.872 |
| [111]: true stress, MPa | 68.605 | 98.579 | 121.273 | 142.312 |

- Compare at equal **plastic** strain: true strain minus stress/E, with E = 63.169 GPa along [001] and 75.759 GPa along
  [111] (my calc from C11 = 106.9, C12 = 60.5, C44 = 28.4 GPa in `Hooke_Al.yaml`). With the total strain instead, a
  correct solver would miss the table by up to 2.1 % at 0.02 (my calc).
- Limit: +/-0.5 %. A bar with elasticity differs from the formula by at most 0.10 %, the elastic stretch is at most
  0.19 % (both my calc), and DAMASK's tolerances add 0.1 %.

**D3. Taylor factor of a random fcc metal (exact and published).** Equal strain in all grains (`isostrain`), at least
1000 random grains, no hardening.

- Rate-independent value: 3.0666 (my calc, all 56 corner stresses of the crystal, 640,000 directions). Published: 3.07
  with a standard deviation of 0.391 between grains (El Shawish and Hure 2018, table E.7,
  https://arxiv.org/pdf/1806.08369), which also quotes 3.067 from Rosenberg and Piehler 1971.
- With n = 20 and a strain rate equal to g0 the mean of stress/xi is 2.9860 (my calc). DAMASK must meet **this** value.
- Limit: +/-1.5 %. The scatter of 1000 random grains is 0.391/sqrt(1000)/3.07 = 0.40 %, three times that is 1.2 %, plus
  the solver tolerance.

**D4. Copper grain structure between two bounds (exact bounds).** `20grains16x16x16.vti` of the DAMASK repository,
copper with C11 = 168.9, C12 = 121.8, C44 = 75.8 GPa. For very many random grains E lies between 109.79 GPa (equal
stress) and 145.35 GPa (equal strain) (my calc). For 20 grains both bounds must be recalculated from the same
orientations. Lying between them is necessary, but never a proof; the proof is the second solver on the same cells,
within +/-1 %.

### 3.10 Smallest useful first version

None is recommended with DAMASK. With the alternative: one crystal or a cube of grains, small strain, CalculiX against
MFront, tests as in section 3.1. Refuse large strain, twinning and texture, because no second solver exists. Run time
and memory: not measured.

### 3.11 Risks, traps, not confirmed

- Issue #116 (open, 2026-11-21), "Two swapped entries in the cI slip-slip interaction matrix": hardening of iron-like
  crystals is wrong for some slip systems. https://github.com/damask-multiphysics/DAMASK/issues
- 3.1.0 repaired "Schmid matrix rotation was inverted" in the Python tools. Older results that used it are wrong.
- NOT CONFIRMED: size of the Linux packages after unpacking; that MSYS2's PETSc is enough apart from the points above.
  The project's website did not answer on 2026-12-25, so its own page on Windows was not read.

---

## 4. Equilipy (added: the second solver for section 1)

1. **Verdict: take now**, as pycalphad's partner. I found no other open program that reads TDB files, has its own
   solver and has present-day packages for Windows. (OpenCALPHAD's Windows program is from 2022.)
2. **Version:** 0.3.3 of 2026-07-20; last commit 7a29c5ed14 of the same day. One maintainer, Sunyong Kwon, Oak Ridge
   National Laboratory. https://pypi.org/pypi/equilipy/json, https://github.com/ORNL/Equilipy
3. **Licence:** "BSD 3-Clause License", "Copyright (c) 2023, Oak Ridge National Laboratory".
   https://raw.githubusercontent.com/ORNL/Equilipy/main/LICENSE. It uses "the Gibbs energy descriptions furnished by
   THERMOCHIMICA" (https://github.com/ORNL-CEES/thermochimica), which is BSD-3-Clause too. The Windows package carries
   OpenBLAS (44.2 MB) and the GCC runtime libraries, but only its own licence text. If we ship it, we must add the
   missing texts. **May ship inside a GPL-3.0 program.**
4. **Windows:** `equilipy-0.3.3-cp312-cp312-win_amd64.whl`, 19,937,148 bytes, 2026-07-20; also for Python 3.10, 3.11,
   3.13 and 3.14. No graphics card.
5. **Size:** 250.1 MB on disk, 79.2 MB download (my sums): Equilipy 58.2 MB, polars with its runtime 168.8 MB, fastexcel
   12.5 MB, others 10.6 MB. polars and fastexcel serve tables only; no module loads them at start. Without them it is
   68.8 MB. That it runs without them is NOT CONFIRMED.
6. **How it runs:** Python library. `read_tdb(path)`, `equilib_single(...)`, `equilib_batch(...)`,
   `scheil_cooling("LIQUID", DB, NPT, delta_T=5.0, ...)`. Results include phase amounts, G, H, S and Cp. Pressure is in
   atm by default: convert, do not assume 1 bar. Child process, progress and exit code as in section 1.6.
7. **What it adds:** the independent second solver for the new study, with another method than pycalphad (section 5). I
   saw no function that draws phase diagrams.
8. **Its own partner:** pycalphad, and the exact values of M1.
9. **Benchmarks:** M1 to M4 with the same limits. This matters more than for pycalphad: its own Scheil test against
   Thermo-Calc allows +/-20 degC. https://github.com/ORNL/Equilipy/tree/main/tests
10. **First version:** section 1.10.
11. **Risks:**
    - Young and kept by one person; reading of TDB files is new in the 0.3 series.
    - Its documentation shows an Al-Cu-Mg-Si file taken from COST 507. That it reads the whole `COST507.tdb` and the
      MatCalc files is NOT CONFIRMED. Test this first: without it the study has no second solver for real alloys.
    - It skips commands that it does not know without a message (section 6).
    - `equilib_batch` uses all processor cores unless `n_cpu` is set.
      https://ornl.github.io/Equilipy/scripting/functions.html
    - "most current Equilipy TDB work focuses on metallic CEF/SUBL-style phases". Salts, slags and gases: refuse.
    - `scheil_cooling()` leaves ordered phases out of its default list. Both solvers must get the same explicit list.
    - Do not take its example databases. `AlCuMgSi_SK.tdb` says "It must not be distributed without permission".

---

## 5. What the pair OpenCALPHAD / pycalphad can check of each other

They read the same database file. That is like two solvers on the same mesh: good supporting evidence, never the only
proof. This holds for every pair of such programs.

**This pair also shares its method.** pycalphad 0.9.0 brought "a new energy minimizer based on the method described by
[Sundman2015]" (https://raw.githubusercontent.com/pycalphad/pycalphad/develop/CHANGES.rst). OpenCALPHAD's minimizer is
headed "Hillert's Minimizer as implemented by Sundman (HMS)" and names the same paper, Computational Materials Science
101 (2015) 127-137 (https://raw.githubusercontent.com/sundmanbo/opencalphad/master/src/minimizer/matsmin.F90). The code
is separate, so a programming error still shows. A weakness of the method can hit both in the same way.

**Equilipy uses another method**, "inspired by Eriksson (1971) and de Capitani and Brown (1987)"
(https://raw.githubusercontent.com/ORNL/Equilipy/main/README.md). So pycalphad with Equilipy is the stronger pair.

**Two such programs can check**

- **Reading the file.** Each has its own reader. This finds wrong defaults, such as the missing `RTLNP` in COST 507 or
  the reference pressure (1 bar or 1 atm).
- **The energy formula of each phase**, by comparing Gibbs energies at fixed compositions, without any search.
- **The search for the stable state.** Here there is a strict rule. At equal temperature, pressure and composition the
  state with the **lower Gibbs energy** is the better one. If the two differ by more than 0.1 J/mol, the higher one is
  wrong. Reason for 0.1: the different gas constants alone make about 0.03 J/mol for a 50:50 solution at
  1000 K (my calc).
- **Reaction temperatures and Scheil curves.**

**They cannot check, in any pairing**

- whether the database describes the real alloy: only M4 and measured data can;
- a phase that is missing from the file or from the list of allowed phases;
- anything that depends on time.

**How close should they be?** The authors of GibbScope, a new program for two-element systems, compared it with two
others (https://arxiv.org/pdf/2611.12616). Against Thermo-Calc the reaction temperatures differ by at most 0.0052 K and
the compositions by 0.000031 (42 systems, 217 reactions). Against pycalphad the median is 0.0009 K, and 383 of
pycalphad's 384 reactions were found. Hence the working limit of 0.1 K for user alloys: about twenty times the largest
published difference, and far below what matters in practice. GibbScope itself is no candidate yet: two elements only,
and its announced source code was not public on 2026-12-25.

**Gas constants differ:** pycalphad 8.3145, OpenCALPHAD 8.31451, Equilipy 8.3144626182. The effect is at most 0.0054 K
in all cases I tried (my calc).

---

## 6. Databases: what may be used and shipped

| Database | Contents | Licence, as read | Follows |
|---|---|---|---|
| `NIST-solder.tdb`, 19 kB | Ag, Bi, Cu, Pb, Sb, Sn | NIST open licence | **may ship inside**, with NIST named as source |
| COST 507, 296 kB | light alloys | "Reproduction is authorised provided the source is acknowledged." | **may ship unchanged**, source named; changes: not stated |
| `iron4cd.TDB`, 422 kB | cast iron | "open access under the CC BY license" (4.0) | **may ship inside**, author named |
| MatCalc `mc_al` 2.037, 309 kB | aluminium alloys | ODbL 1.0, contents DbCL 1.0 | **optional download**, unchanged, with notice |
| MatCalc `mc_fe` 2.062, 489 kB | steels | same | same |
| MatCalc `mc_ni` 2.036, 417 kB | nickel alloys | same | same |
| SGTE binary collection, 2773 sets | 1238 two-element systems | CC BY 4.0 by Crossref and OpenAlex | **owner decides** after opening the record by hand |
| LibreCalphad databases | steels, mostly Fe-C so far | MIT | may ship; too early to use |
| NIMS CPDDB | many two- and three-element systems | permission needed | **not allowed** |
| SGTE extracts in the OpenCALPHAD repository | pure elements, some steels | none stated | **do not ship** |

**Sources and exact words**

- **NIST:** "you are hereby granted the non-exclusive irrevocable and unconditional right to print, publish, prepare
  derivative works and distribute the NIST data, in any medium". Also: "Modified works should carry a notice stating
  that you changed the data". https://www.nist.gov/open/license. NIST's Standard Reference Data are different: all
  rights reserved.
- **COST 507:** copyright notice of the report (link in M3). The TDB file has no licence line of its own. That the
  notice also covers the file is my reading, NOT CONFIRMED.
- **iron4cd:** `examples` of https://github.com/sundmanbo/opencalphad; author B. Hallstedt.
- **MatCalc:** https://www.matcalc.at/index.php/databases/open-databases; author Erwin Povoden-Karadeniz, TU Wien. The
  ODbL demands (https://opendatacommons.org/licenses/odbl/1-0/):
  - keep the licence and the notices with the file (4.2);
  - a changed or trimmed file stays under the ODbL and must be offered (4.4, 4.6);
  - whoever publishes a result adds "Contains information from DATABASE NAME, which is made available here under the
    Open Database License (ODbL)." (4.3). Our report should print this line by itself.
  - The Free Software Foundation calls the ODbL "incompatible with the GNU GPL" but sees "no reason to avoid using data
    released this way". So the file stays a separate file and is never copied into our code.
    https://web.archive.org/web/20261224061503/https://www.gnu.org/licenses/license-list.html
  - Commercial use is allowed: "These rights explicitly include commercial use" (DbCL 2.1).
- **SGTE collection:** Hallstedt, Calphad 89 (2025) 102833, https://doi.org/10.1016/j.calphad.2025.102833. The files can
  be seen at https://phasediagrams.org, which states no licence. The authors of GibbScope ship it "unmodified under the
  CC BY 4.0 license" (section 5).
- **LibreCalphad:** https://github.com/mfrichtl/librecalphad-databases
- **NIMS:** "No reproduction, republication or distribution to third parties of any content is permitted without written
  permission of NIMS." and "Web scraping of data is prohibited!" https://cpddb.nims.go.jp/en/

**What the two readers do not accept**

I read the source of both readers and compared it with the files; nothing was run.

| File | Lines that are not common TDB | What to do |
|---|---|---|
| `NIST-solder.tdb` | none | use as it is |
| `COST507.tdb` | mass of yttrium written `8.89059+01`; 7 lines with a blank in `REF: 0`; one broken line for B-Hf-Ti | repair as in pycalphad's test copy |
| `mc_al` 2.037 | 13: 7 `HMVA`, 3 `ADD_COMPOSITION_SET`, `REFERENCE_ELEMENT`, `ATTACH_CONTRIBUTION`, `SE` | remove; leave out phase GP_MAT |
| `mc_fe` 2.062 | 36: 21 `HMVA`, 12 `ADD_COMPOSITION_SET`, `REFERENCE_ELEMENT`, `ATTACH_CONTRIBUTION`, one reference list | remove; leave out phase BCC_B2 |
| `mc_ni` 2.036 | 25: 13 `HMVA`, 9 `ADD_COMPOSITION_SET`, the same three | remove; leave out phase BCC_B2 |

- **pycalphad stops** at such a line with "Invalid TDB syntax".
  https://raw.githubusercontent.com/pycalphad/pycalphad/develop/pycalphad/io/tdb.py
- **Equilipy goes on without a message.** It skips unknown commands and takes 0 for a number that it cannot read. For
  the mass of yttrium this does no harm: the calculation uses Equilipy's own table of atomic masses first.
  https://raw.githubusercontent.com/ORNL/Equilipy/main/equilipy/database_ir/tdb.py and `runtime.py` next to it
- pycalphad's repaired copies show that this is enough for its reader: `examples/databases/mc_fe_v2.059.pycalphad.tdb`
  and `pycalphad/tests/databases/COST507.tdb` in its repository. For the three newer MatCalc files it is NOT CONFIRMED.
- Why two phases are left out: `ATTACH_CONTRIBUTION` completes the energy of exactly these phases, so without the line
  their energy is wrong. The file itself calls GP_MAT "Metastable", so melting is not affected. BCC_B2 may be a real
  phase in some alloys. The report must name it as left out: two solvers that both leave it out would agree and hide the
  gap. Later the line can be rewritten in the common form (`DIS_PART`), which both readers know.
- Clean the text **in memory only**. The file on disk stays as published, so no changed database is passed on (my
  reading of the ODbL).

---

## 7. Published phase diagrams with complete numbers

| Source | What it gives | Use |
|---|---|---|
| NIST solder pages (M2) | every reaction with temperature (0.1 K) and all compositions (0.01 mass %), plus the file | best: M2 |
| COST 507 report, volume 2 | reaction tables (0.1 K, 0.001 in x) and all parameters, system by system | M3 |
| Chen et al. 2009 | invented system with an exact solution | best for solver tests: M1 |
| BIPM fixed points | measured eutectic temperatures, 0.005 to 0.025 K | M4 |
| Moon et al. 2000 | measured Sn-Ag-Cu eutectic: 3.5 +/- 0.3 % Ag, 0.9 +/- 0.2 % Cu, 217.2 +/- 0.2 degC | M4 |

The contents page of the COST 507 report lists 79 two-element and 23 three-element systems (my count). I checked
three of them (M3). Each further one must be recalculated from its parameters first, because Al-Si showed that a printed
table can be wrong. Pictures of phase diagrams without a table are not usable as a reference.

---

## 8. AGPL: what it means for DAMASK

- **Joining is allowed.** Section 13 of the AGPL gives "permission to link or combine any covered work with a work
  licensed under version 3 of the GNU General Public License into a single combined work". The DAMASK part stays AGPL.
  https://raw.githubusercontent.com/damask-multiphysics/DAMASK/master/COPYING
- **A separate program is simpler.** Started by command line and read through files, it keeps its licence to itself:
  "pipes, sockets and command-line arguments are communication mechanisms normally used between two separate programs."
  https://web.archive.org/web/20261130235214/https://www.gnu.org/licenses/gpl-faq.html
- **If we pass it on,** we must offer its source and licence text. A Windows version made by us would have to be
  published under the AGPL.
- **The network rule** applies "if you modify the Program" and others use it over a network. It does not touch an
  unchanged program on the user's own PC.
- **The Python tools are AGPL too.** Do not import `damask` in our process. Write and read VTI, YAML and HDF5 ourselves.
- **Do not copy its material files.** They belong to the AGPL repository. Take the values from the papers they cite.
- The program already follows this pattern with OpenCourant (THIRD_PARTY_NOTICES.md).

---

## 9. Which of the program's alloys does an open database cover?

| Alloy in core/materials.py | Database | State |
|---|---|---|
| 6061, 7075 | `mc_al` | named: "tested for Al-Cu-Fe-Mg-Mn-Si-Zn wrought and cast Al-alloys 2xxx, 6xxx and 7xxx" |
| 5052, 3004 | `mc_al` | elements present, but these series are not named; compare with handbook values first |
| 304, 304L, 316 | `mc_fe` | named: "austenitic stainless steels"; check each composition against the printed limits |
| 4140, 1018, 1020 | `mc_fe` | not named, but the elements are there; check each composition against the limits |
| 17-4PH | `mc_fe` | **outside**: copper is 3.00 - 5.00 %, the file allows less than 1 % |
| AZ31B | COST 507 | Al-Mg-Zn and Al-Mg-Mn are assessed; the four together are not |
| Ti-6Al-4V | none | COST 507 has Al-Ti, Al-V and Ti-V, but not the three together |
| brass C36000 | none | COST 507 has Cu-Zn but no lead |

Copper in 17-4PH: product data sheet of Cleveland-Cliffs,
https://d1io3yog0oux5.cloudfront.net/_7ce3a04c09e74bf31ff5f89fc888db25/clevelandcliffs/db/1190/10503/file/CLF_ProductData_17-4-PHSS_052021.pdf.
The limits are printed in the head of each MatCalc file. `mc_al` is "optimized in the Al-rich part, X(Al)>0.9".

---

## 10. Not read, and how I calculated

**Sources that could not be read (none was circumvented)**

- damask-multiphysics.org, damask.mpie.de and www.gnu.org did not answer. For GNU I used the Internet Archive's copy.
- ScienceDirect (Hallstedt 2025), Springer (Chen 2009) and SINTEF refused automated reading. The RWTH record of the SGTE
  collection and Innomat ask for a check by a human.
- Not opened: the papers of Rosenberg and Piehler (1971) and Hosford et al. (1960); values are quoted from sources that
  cite them.

**My calculations**

- Lines that the readers do not accept: I split the files as pycalphad's reader does and compared each command and each
  parameter type with its lists.
- Reactions of M2 and M3: own small solver. It sets the chemical potentials of both elements equal in all phases, with
  the parameters of the file or report, and solves by Newton's method in logarithms of the compositions.
- M1: the formula given there; the three-element Scheil path was integrated in two different ways with the same result.
- Step error of Scheil curves: the same stepwise calculation that such programs do, with 5 to 0.01 K steps, against the
  exact values of M1.
- D1: averages over the layers, checked with a one-dimensional Fourier calculation on 3 to 192 cells.
- D2: closed formula, checked by integration with 20,000 steps (same to 4 decimals). The effect of elasticity and of the
  way of loading comes from a second integration that includes the elastic strain.
- D3: all corner stresses of the 24 slip conditions, then the average over a uniform grid of pull directions; the grids
  with 160,000 and 640,000 directions agree to 6 decimals.
- D4: averages of stiffness and compliance over all orientations, checked with 20,000 random orientations.
