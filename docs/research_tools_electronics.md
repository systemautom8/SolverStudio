# ngspice, DEVSIM, MuMax3 and WarpX: take them or not? (research, source-checked)

Compiled 2026-12-25 for plan item S2 (electric circuits) and for the tools DEVSIM, MuMax3 and WarpX named in
docs/PLAN_2026-12-24.md. Research only: nothing was installed, built or run, and no solver was started.

**Overview**

- **ngspice 47** (electric circuits): **take now**. Licence: separate program only, shipped in the solver pack
  (optional download). Windows: yes, ready builds. Size: 14 MB of files are enough (whole archive 57 MB on disk); its
  second solver VACASK 93 MB.
- **DEVSIM 2.13.1** (semiconductor devices): **take later**, a niche. Licence: may ship inside the program; planned as
  an optional download. Windows: yes, ready PyPI wheel. Size: 37 MB on disk with its math library.
- **MuMax3 3.12** (magnetic films of nm to µm, NVIDIA cards only): **take later, and OOMMF before it**. Licence:
  optional download only, fetched from the maker's server. Windows: yes, ready build. Size: 292 MB download, 416 MB on
  disk. OOMMF is in the public domain, runs on any PC and takes 77 MB on disk.
- **WarpX 26.12** (charged particles, plasma): **take later, only if the owner wants such studies**. Licence: optional
  download, in an environment of its own. Windows: yes, conda-forge. Size: 192 MB download, 962 MB on disk.

**Findings that matter for the plan**

1. The official Windows archive of ngspice carries the file `libomp140.x86_64.dll`. Microsoft writes that "the required
   libomp DLLs aren't redistributable". That file must not go into our pack. Section 1.3 gives the ways round it.
2. The official Windows program of Xyce is not the open version: it contains "proprietary models". It cannot go into the
   pack. **VACASK 0.4** is an open and independent circuit solver with a ready Windows archive (section 1.8).
3. PySpice and Ubermag are interfaces to other solvers. They cannot be the second solver.
4. For magnetic films, OOMMF comes first: public domain, no graphics card needed, and its conda-forge package needs only
   what the solver pack already has. MuMax3 is then the second solver on PCs with an NVIDIA card.
5. WarpX cannot join the pack's present environment: it needs HDF5 2.1 or newer, the pack has HDF5 1.14.6.
6. Two usual check values are too weak (my calc). The depletion formula misses the peak field of an unequal p-n junction
   by 29 %. WarpX's own check of a planar diode accepts 20 % error, while a current 10 % too small moves the potential
   in mid-gap by only 1.3 % of the voltage. The limits below are set with that in mind.

**Rules used in this file** (same as docs/research_closeout_structural.md)

- Every version, date, size, licence term and reference value was read from the URL next to it, opened on 2026-12-24 or
  2026-12-25. Text in "double quotes" is quoted as the source writes it.
- My own calculations are marked **(my calc)**, with the formula. They were small Python calculations; no solver ran.
- Names of study types of this program also stand in quotes, for example "Electronics cooling".
- What an opened source did not confirm is marked **NOT CONFIRMED**.
- Pass limits are fixed here, before any run, with their reason.
- Contents of archives were read from the directory at the end of the file on the server. The programs themselves were
  not downloaded.
- Sources that could not be read, and what was not checked, are listed in section 5.

---

## 1. ngspice

### 1.1 Verdict

**Take now.** It adds a study type that is missing (electric circuits). It is small, maintained and runs from the
command line. Exact answers exist for its basic outputs, an independent open solver has a Windows build, and the losses
of the parts can feed the existing study "Electronics cooling". Two conditions: start it as a separate program, and do
not pass on the OpenMP file of the official archive.

### 1.2 Version and maintainers

- Release 47: "ngspice release 47, August 11th, 2026". Before it: 46 (March 29th, 2026) and 45.2 (September 6th, 2025).
  https://ngspice.sourceforge.io/news.html
- Last commit 2026-12-23, "Fix bug 918 sprintf -> snprintf", by Holger Vogt, on the branch for release 48.
  https://sourceforge.net/p/ngspice/ngspice/ci/pre-master-48/log/
- Project administrators: dwarning, h_vogt, nicolati, pnenzi (https://sourceforge.net/p/ngspice/bugs/). Authors of the
  manual: Holger Vogt, Giles Atkinson, Dietmar Warning, Paolo Nenzi
  (https://ngspice.sourceforge.io/docs/ngspice-manual.pdf, called "manual" below).

### 1.3 Licence

Main text: https://sourceforge.net/p/ngspice/ngspice/ci/master/tree/COPYING

| Part | Licence as written there | Consequence |
|---|---|---|
| most of ngspice | "The ngspice license is the `Modified BSD' license." | free to ship |
| `src/maths/KLU`, `src/tclspice.c` | "LGPLv2" | free to ship, offer the source |
| `src/frontend/numparam` | "LGPLv2 or newer" | same |
| `src/osdi` | "MPLv2.0" | same |
| `src/xspice` | "public domain", but `icm/table`: "GPLv2 or newer" | same; `table.cm` can be left out |
| BSIM4 4.8.3 (`b4ld.c`) | "Licensed under Educational Community License, Version 2.0" | see below |
| HiSIM2 (`hsm2ld.c`) | own terms with a rule on charging | see below |
| manual | "Creative Commons Attribution Share-Alike (CC-BY-SA) v4.0" | link to it |
| 19 precompiled models `*.osdi` (5.7 MB) | not named in COPYING | leave them out |
| vendor models in `examples` | not covered by COPYING | leave them out |
| `libomp140.x86_64.dll` (0.7 MB) | Microsoft, see below | must not be passed on |

- **HiSIM2**, word for word: "1. The users agree not to charge for Hiroshima University and STARC code itself but may
  charge for additions, extensions, or support." and "2. In any product based on the software, the users agree to
  acknowledge Hiroshima University and STARC that developed the software. This acknowledgment shall appear in the
  product documentation." https://sourceforge.net/p/ngspice/ngspice/ci/master/tree/src/spicelib/devices/hisim2/hsm2ld.c
  Debian's record files the same folder under BSD-3-clause, which does not match this header.
  https://metadata.ftp-master.debian.org/changelogs/main/n/ngspice/unstable_copyright
- **BSIM4**: the Educational Community License 2.0 "consists of the Apache 2.0 license, modified to change the scope of
  the patent grant" (https://spdx.org/licenses/ECL-2.0.html). It is compatible with GPL version 3, not with version 2.
  This is second-hand from https://en.wikipedia.org/wiki/Educational_Community_License; the FSF page could not be read.
- **OpenMP file**: "Support currently isn't available for production code, since the required libomp DLLs aren't
  redistributable."
  https://learn.microsoft.com/en-us/cpp/build/reference/openmp-enable-openmp-2-0-support?view=msvc-170 (page dated
  2023-07-05). The manual (12.10) confirms that the Visual Studio build uses `/openmp:llvm`.
- **Limits on commercial use or on publishing benchmarks:** none found in these texts. The only rule on money is rule 1
  of HiSIM2 above.

**What follows: separate program only.** Do not link the ngspice library into this GPL-3.0 program, because HiSIM2's
rules are not those of the GPL. As a program of its own beside ours it is an aggregate; the GPL-3.0 says: "Inclusion of
a covered work in an aggregate does not cause this License to apply to the other parts of the aggregate." (LICENSE of
this repository, section 5). Name Hiroshima University and STARC in the licence notes of the user guide.

Three ways to deliver it, the best one first:

1. **Own build of the console program with MSYS2**, with `--disable-openmp`, `--with-fftw3=no` and `--with-readline=no`
   (all three in the manual, chapter 28.1), without `table.cm`. No GPL part and no Microsoft file. Add `--enable-cider`
   to keep the device solver that section 2.8 uses. Recommended for the pack.
2. **The program fetches the official archive from SourceForge** when the user asks for it. We pass on nothing. The
   server publishes an MD5 sum: 550f3a5a278ddcb464470878aa173482
   (https://sourceforge.net/projects/ngspice/rss?path=/ng-spice-rework/47).
3. **The ready MSYS2 package.** Every part has an open licence, but it depends on FFTW (GPL-2.0-or-later) and readline
   (GPL-3.0-or-later). HiSIM2's rule 1 beside GPL libraries is a question for a lawyer. The owner would have to decide.

### 1.4 Windows

| Source | File or package | Size | Date |
|---|---|---|---|
| official, programs | `ngspice-47_64.7z` | 13,814,879 bytes | 2026-08-11 |
| official, library | `ngspice-47_dll_64.7z` | 4,385,088 bytes | 2026-08-11 |
| official, with FFTW | `ngspice-47_fftw_64.7z` | 7,335,093 bytes | 2026-08-11 |
| MSYS2 | `mingw-w64-ucrt-x86_64-ngspice` 47-1 | 3.46 MB | 2026-09-07 |
| conda-forge, win-64 | 41 | not used | 2024-03-25, too old |

- Official files: https://sourceforge.net/projects/ngspice/files/ng-spice-rework/47/ ; the first one is "MS Windows
  executable, 64 bit, GUI and console, incl. XSPICE code models, OpenMP, examples, tests, manual". It is "For MS Windows
  (64 bit, Windows 10 or up)" (https://ngspice.sourceforge.io/download.html).
- MSYS2: https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-ngspice ; SHA-256
  a9f615da61165c79a904232641e5c3e31fcc5b21c01b1018965b95d543faadf4. KiCad's MSYS2 package uses it. Build recipe:
  https://raw.githubusercontent.com/msys2/MINGW-packages/master/mingw-w64-ngspice/PKGBUILD
- conda-forge: https://api.anaconda.org/package/conda-forge/ngspice . PyPI has no package named ngspice (404).
- Own build: Visual Studio 2022 or 2026, or MSYS2 with `./compile_min.sh` (manual 28.2). The way is proven: MSYS2 built
  release 47 with its own tools (console program, window program and library).
- Needs only a processor. No graphics card.

### 1.5 Size on disk

- Official archive unpacked: 811 files, 56,970,477 bytes (sum in the archive's own directory).
- Enough for us: 14,434,452 bytes (my calc, sum of the listed sizes): `ngspice_con.exe` 7,641,600; `sndfile.dll`
  2,603,520; `samplerate.dll` 1,592,320; `libomp140.x86_64.dll` 698,784; seven code models `*.cm` 1,554,944; `ivlng`
  files 296,448; `COPYING` 45,714; `spinit` 1,122.
- MSYS2: 24.55 MB, and at most 69 MB with every package it depends on complete (my calc: 24.55 + FFTW 37.24 + readline
  2.56 + termcap 0.05 + GCC runtime 0.17 + 2.57 + 1.39 + 0.41 + winpthread 0.07, installed sizes of the MSYS2 pages).

### 1.6 Running it without a window

- Program: "In the MS Windows release of ngspice its binary is distributed as ngspice_con.exe." (manual 14.2).
- Call: `ngspice_con -n -b -r out.raw -o out.log deck.cir`. `-b` is batch mode, `-r` the result file, `-o` the log,
  `-n` keeps a user's own `.spiceinit` out.
- Input: a SPICE netlist (text). There is no mesh. Results: a "raw" file, text or binary (`set filetype=ascii`), with
  title, variable names, number of points and values. The file is simple enough for an own reader.
- `.meas` "may not be used in batch mode (-b command line option), if an output file (rawfile) is given at the same
  time" (manual 11.4.2). So calculate averages from the raw file ourselves.
- Power of a part: `.probe p(R1)` writes a vector `r1:power` (manual 11.6.5.3).
- Exit code: not enough as a check. The manual (14.5) says that "sometimes ngspice will continue, deliver wrong results
  and exit with error code 0 (no error detected!)". `set strict_errorhandling` in `spinit` gives exit code 1 for errors
  in the netlist. Always check as well: last time in the raw file, number of points, words "Error" and "failed" in the
  log.
- Progress: the last time in the growing raw file. Stop: end the process that we started.
- As a library: `ngSpice_Init`, `ngSpice_Circ`, `ngSpice_Command` and call-backs with a percent value
  (https://ngspice.sourceforge.io/shared.html). Not needed, and not wanted because of 1.3.

### 1.7 What it adds here

- **New study type "Electric circuit".** No solver in `solverstudio/core/solver_table.py` treats circuits.
- **Feeds "Electronics cooling"** (`solverstudio/modules/electronics`, solved by scikit-fem, CalculiX and Elmer, with
  moving air by OpenFOAM and Elmer). Every component there has a power `P` in W that the user must type in. A circuit
  run can deliver it, and the calculated temperature can go back into the resistances (benchmark N4).
- Its built-in device solver CIDER offers "accurate, one- and two-dimensional numerical device models based on the
  solution of Poisson's equation, and the electron and hole current-continuity equations" (manual, chapter 26). That is
  a second solver for DEVSIM.

### 1.8 Second solver for every output

| Output | Exact reference | Second solver |
|---|---|---|
| operating point, DC sweep | diode with resistor (N2), resistor networks | VACASK; own nodal analysis |
| time signals | RLC step (N1), switched converter (N3) | VACASK; own nodal analysis |
| AC gain and phase | transfer function (N1) | VACASK; own nodal analysis |
| loss of each part, efficiency | N1, N3, and power in = power out | VACASK; own nodal analysis |
| spectrum | Fourier series of a known wave | none needed: we calculate it from the time signal |

**VACASK 0.4** (Árpád Bűrmen, EDA Laboratory, University of Ljubljana,
https://codeberg.org/arpadbuermen/VACASK/raw/branch/main/README.md) is the recommended second solver.

- Release 0.4 of 2026-12-23; before it 0.3.4 of 2026-09-13; last commit 2026-12-24.
  https://codeberg.org/api/v1/repos/arpadbuermen/VACASK/releases
- Licence: GNU AGPL-3.0 (https://codeberg.org/arpadbuermen/VACASK/raw/branch/main/LICENSE). Separate program, offer the
  source. Its model compiler `openvaf-r.exe` is GPL-3.0
  (https://raw.githubusercontent.com/OpenVAF/OpenVAF-Reloaded/master/LICENSE).
- Windows: `vacask_0.4_windows-x86_64.zip`, 32,168,214 bytes, 696 entries, 93,348,070 bytes unpacked, of which the model
  compiler 48,002,560 and the solver 23,081,073.
  https://codeberg.org/arpadbuermen/VACASK/releases/download/_0.4/vacask_0.4_windows-x86_64.zip
- "VACASK is not a SPICE clone." Own code base, other convergence test, other matrix solver (KLU). "Results are written
  in SPICE raw file format", so one reader serves both.
  https://codeberg.org/arpadbuermen/VACASK/raw/branch/main/docs/index.md
- Use its own `diode.va`. The models in its folder `devices/spice` (diode, bipolar, MOS 1 to 9) were converted from the
  SPICE3 code. They check the numerics, not the model equations. Say so on the result page when they are used.
- There is no switch among its device files. Use a behavioral source, which it compiles by itself.
- Its constants are the old SPICE2 values (q = 1.6021918e-19, k = 1.3806226e-23). ngspice uses 1.6021766208e-19 and
  1.38064852e-23. The thermal voltage differs by 0.003 %. Expect that difference; do not tune it away.
- Trap: "By default the simulator aborts on any error except a failed `analysis`". Write `abort always` in the netlist.

**Own nodal analysis** (SciPy; R, L, C, sources, switches, diode) fits the pattern of this program and is exact in time
for switched linear circuits (matrix exponential, as used for N3).

**Not suitable as second solver**

- **Xyce 7.10** (Sandia; source code GPL-3.0, https://raw.githubusercontent.com/Xyce/Xyce/master/COPYING): "The provided
  executables are the “XyceNF” version of the code, rather than the open-source version. These binaries include
  proprietary models that we cannot release in source form, but that we can distribute as executable code. The team no
  longer provides open-source binaries" (https://xyce.sandia.gov/downloads/executables/). Own build: "Compiling Xyce on
  Windows is not a small task at the moment" (https://raw.githubusercontent.com/Xyce/Xyce/master/INSTALL.md). A user may
  install it himself (`Install_XyceNF_7.10.0.zip`, 41,336,327 bytes).
- **PySpice 1.5** (GPLv3, last release 2021-05-15): an interface to ngspice and Xyce. https://pypi.org/pypi/PySpice/json

### 1.9 Benchmarks and pass limits

**N1. RLC circuit, voltage step and frequency response**

- Circuit: 10 V source, R = 10 Ω, L = 1 mH, C = 1 µF in series. Start with no current and an empty capacitor. Run 2 ms,
  time step at most 1 µs, trapezoidal rule, `reltol=1e-6`.
- Exact (my calc from L di/dt + R i + v = V and i = C dv/dt): v(t) = V [1 − e^(−αt) (cos ωt + (α/ω) sin ωt)] with
  α = R/(2L) = 5000 1/s and ω = √(1/(LC) − α²) = 31,224.99 rad/s.
- Values: peak 16.04679 V at 100.611 µs; v(500 µs) = 10.80458 V; v(1 ms) = 9.93589 V; energy lost in R = CV²/2 =
  50.000 µJ. Frequency response v/V = 1/(1 − ω²LC + jωRC): at 5,032.921 Hz gain 3.162278, phase −90.000°; at
  50,329.21 Hz gain 0.01009586, phase −178.1705°.
- **Limits:** voltages within 10 mV (0.1 % of the source) at all times; peak time within 0.1 µs; energy within 0.1 %;
  gain within 0.01 %, phase within 0.01°.
- **Reason:** the trapezoidal rule with steps of 1 µs errs by at most 0.019 % of the source and 0.025 % in the energy
  (my calc). A wrong rule fails: backward Euler with the same step misses the peak by 1.8 %. The frequency response has
  no time steps, so only rounding remains.

**N2. Diode and resistor, DC**

- Circuit: 5 V, 1 kΩ, diode with IS = 1e-14 A, N = 1, all other parameters at their defaults; 27 °C; `reltol=1e-6`.
- Exact: I = (nVT/R) W[(IS R/(nVT)) e^((V + IS R)/(nVT))] − IS, with the Lambert W function
  (https://en.wikipedia.org/wiki/Diode_modelling).
- Values (my calc): with ngspice's constants I = 4.307112 mA, diode voltage 0.692888 V, diode loss 2.984345 mW, resistor
  loss 18.551217 mW. With VACASK's constants 4.307132 mA and 0.692868 V.
- **Limits:** each program within 0.01 % of its own exact value; both programs within 0.01 % of each other.
- **Reason:** the constants alone make 0.003 %. The extra conductance `gmin` changes nothing in the first eight digits.
  0.01 % leaves a factor of three and still finds a temperature that is wrong by 0.1 K, which moves the diode voltage by
  0.024 % (my calc: dV/dT = (V − EG − 3VT)/T with ngspice's defaults EG = 1.11 and XTI = 3).

**N3. Step-down converter in its steady state, with the loss of each part**

- Circuit: 12 V; two switches in a half bridge, each 10 mΩ closed and 1 GΩ open; coil 22 µH with 20 mΩ; output capacitor
  100 µF with 10 mΩ; load 1 Ω; 100 kHz; duty 0.4 between the middles of the edges; edges 1 ns; time step at most 20 ns.
  Start from the periodic state below and run 10 periods.
- Exact (my calc): L di/dt = u − (Rs + RL) i − vo, C dv/dt = i − vo/Rload, vo = (i + v/ESR)/(1/Rload + 1/ESR), with u =
  12 V or 0. Both intervals solved with the matrix exponential, and the state after one period set equal to the start.

| Quantity | Exact value | Limit |
|---|---|---|
| coil current when the upper switch closes / opens | 4.005469 A / 5.315719 A | 0.2 % |
| capacitor voltage when the upper switch closes | 4.657880 V | 0.1 % |
| mean output voltage | 4.660194 V | 0.1 % |
| ripple of the output, peak to peak | 18.944 mV | 1 % |
| input power / load power | 22.374677 W / 21.717458 W | 0.2 % |
| loss of upper switch / lower switch | 87.487 mW / 131.119 mW | 0.3 % |
| loss of coil / capacitor | 437.211 mW / 1.403 mW | 0.3 % / 1 % |

- Also required: input power minus all losses and load below 0.1 % of the input power; first and last period equal
  within 0.05 %.
- **Reason:** one edge that is late by 1 ns changes the output voltage by 0.025 % and the current by 0.028 % (my calc).
  Losses go with the square of the current, 0.06 %. The limits leave a factor of four to five. The capacitor loss hangs
  on the small ripple, so it gets 1 %.

**N4. Circuit and temperature in a loop**

- 2 A through a resistor of 0.1 Ω at 25 °C that rises by 0.4 % per K; thermal resistance to the air 40 K/W; air 25 °C.
- Exact (my calc): with g = Rth I² R0 = 16 K, the rise is g/(1 − g α) = 17.09402 K; power 0.4273504 W; without the
  feedback it would be 16 K. The loop reaches 0.0001 % after five passes.
- **Limit:** 0.1 % of the rise. **Reason:** the circuit part is exact to rounding and the loop converges fast; 0.1 % is
  one sixtieth of the 6.4 % effect that is tested.
- **Must be refused:** 8 A. Above I = 1/√(Rth R0 α) = 7.906 A there is no steady state. The program must report thermal
  runaway, not a number.
- Second pass: replace the 40 K/W by a real board in "Electronics cooling" and require that the power sent equals the
  power received to all printed digits.

### 1.10 Smallest useful first version

- **Inputs:** a netlist file, or a table of parts: R, L, C, coupled coils, sources (constant, sine, pulse, points),
  controlled sources, switches, diodes. Analyses: operating point, DC sweep, time run, frequency response. For the link:
  which part of the circuit is which component on the board.
- **Outputs:** voltages, currents, loss of each part, efficiency, energy balance; a button that sends the losses to
  "Electronics cooling".
- **Must be refused, with the reason:**
  - `.control` blocks and the commands `shell`, `source`, `codemodel` and `pre_osdi` in a user's netlist. The manual
    (13.5.79) describes `shell` as "Call the operating system's command interpreter". A netlist from the internet could
    run programs.
  - `.include` of files outside the folder of the netlist;
  - encrypted vendor models, and models of other programs that ngspice reads only in a compatibility mode;
  - `.tf` (bug 911 below), nodes without a DC path, a run that ends before the asked time, a loop with thermal runaway;
  - bipolar and MOS transistors at first. Later as "checked against converted SPICE3 models", with that wording.
- **Parts of the work:** pack component with licence notes; netlist reader with a list of allowed cards; deck writer and
  raw reader; the same for VACASK; own nodal analysis; tests N1 to N4 and the refusals; link to "Electronics cooling";
  window and user guide. The plan's "3-4 d" for S2 was written for "exact circuits" only. The second solver comes on
  top.
- **Run time and memory:** N1 needs about 2,000 time steps and N3 about 5,000, with fewer than ten unknowns each. Times
  and memory are NOT CONFIRMED, because nothing was run; measure them before the budget is set.

### 1.11 Risks, traps, NOT CONFIRMED

From the bug tracker (https://sourceforge.net/p/ngspice/bugs/, 152 open entries on 2026-12-24):

- #911 (open): "ngspice 47 .tf reports results after DC operating point failure". It prints numbers, and the exit code
  says that all is well.
- #879 (open, accepted): "A failed transient step is retried from its own failed Newton iterate". A run stops with
  "timestep too small" and names a part that is not to blame.
- #675 (open): "KLU Bugs: Generate false result", with resistors of 1e-12 Ω. Keep the default matrix solver (Sparse) and
  refuse resistances below 1e-6 Ω in the first version.
- #714 (open, accepted): "Datapoint number not updated in .raw file when simulation fails". The reader must not trust
  the number of points in the header.
- #833 to #837 and #590: errors in the scaling of its Fourier analysis. Calculate spectra ourselves.
- #848: `rshunt` with a behavioral capacitor "silently defeats transient LTE timestep refinement".
- #901: a linear sweep with two points gives one point since release 44.

NOT CONFIRMED: run times and memory; whether `ngspice_con.exe` starts without `sndfile.dll` and `samplerate.dll`; that
the own build with the three options of 1.3 passes ngspice's tests; the licences of all parts inside VACASK's archive;
VACASK's exit codes on Windows; the legal reading of HiSIM2's rule 1 beside GPL libraries.

---

## 2. DEVSIM

### 2.1 Verdict

**Take later.** The licence is clean, a small Windows wheel exists and published results are at hand. But it only adds
semiconductor physics, which no present study needs or can use as a check. Take it when somebody asks for diode or
transistor design. Best alternative until then: ngspice, with data-sheet models in the circuit and with CIDER for the
device equations.

### 2.2 Version and maintainers

- 2.13.1, on PyPI since 2026-12-20 (https://pypi.org/pypi/devsim/json). Before it 2.13.0 (2026-12-12), 2.12.0
  (2026-11-16) and 2.11.2 (2026-10-24): about one release a month.
- Last commit 2026-12-20. https://github.com/devsim/devsim/commits/main.atom
- Maintained by DEVSIM LLC (Juan E. Sanchez). Paper: JOSS, DOI 10.21105/joss.03898, 15 February 2022.
  https://www.theoj.org/joss-papers/joss.03898/10.21105.joss.03898.pdf

### 2.3 Licence

- DEVSIM: Apache License 2.0. https://raw.githubusercontent.com/devsim/devsim/main/LICENSE
- Parts named in https://raw.githubusercontent.com/devsim/devsim/main/NOTICE : Boost (Boost licence), COLAMD, Eigen
  (MPL-2.0), LAPACK (BSD), SuperLU (BSD), Symdiff (Apache), UMFPACK 5.1 and AMD 2.2 (LGPL-2.1 or later).
- UMFPACK comes as a DLL of its own, "available as a shared library distributed with the software"
  (https://devsim.net/solver.html). Its notice asks that the user documentation cites its copyright, its licence and
  "Used by permission."
- Math library: the wheel contains none. **MKL is optional.** Since 2.13.1: "If the scipy-openblas32 Python module is
  installed, its math library will be loaded" (https://raw.githubusercontent.com/devsim/devsim/main/CHANGES.md, link
  marks left out). scipy-openblas32 is BSD-2; MKL has the "Intel Simplified Software License"
  (https://pypi.org/pypi/mkl/json). Take OpenBLAS and leave MKL out.
- No MPI, METIS, SCOTCH, Triangle or TetGen in the wheel's file list.
- **What follows: may ship inside a GPL-3.0 program**, with NOTICE and licence texts. "Apache 2 software can therefore
  be included in GPLv3 projects" (https://www.apache.org/licenses/GPL-compatibility.html). By the house rule for
  specialist tools it is planned as an optional download. No limit on commercial use or benchmarks was found.

### 2.4 Windows

- Yes, official wheel on PyPI: `devsim-2.13.1-cp39-abi3-win_amd64.whl`, 4,633,925 bytes, 2026-12-20, for Python 3.9 and
  newer. A second one for free-threaded Python 3.15: `devsim-2.13.1-cp315-abi3t-win_amd64.whl`, 4,633,919 bytes.
  https://pypi.org/pypi/devsim/json
- Math library: `scipy_openblas32-0.3.34.481.8-py3-none-win_amd64.whl`, 8,100,622 bytes, 2026-12-24.
  https://pypi.org/pypi/scipy-openblas32/json
- Not on conda-forge (404). It may need Microsoft's Visual C++ runtime
  (https://raw.githubusercontent.com/devsim/devsim/main/INSTALL.md); the solver pack contains it (`vc14_runtime`).
- Processor only.

### 2.5 Size on disk

DEVSIM 10,758,483 bytes + OpenBLAS 26,651,320 bytes = 37.4 MB (my calc, sums of the wheels' own directories). NumPy is
in the program already. The variable `DEVSIM_MATH_LIBS` can point to another OpenBLAS, so the pack's own copy might
serve and save 26.7 MB; NOT CONFIRMED for the pack's file.

### 2.6 Running it without a window

- A Python library; there is no program to call. Run it in a Python process of its own, so that a crash cannot close the
  window and so that it can be stopped.
- Meshes: own 1-D and 2-D mesher; larger meshes from Gmsh, but "DEVSIM supports reading version 2.2 meshes from Gmsh"
  only (https://devsim.net/meshing.html), option `-format msh2`. Not MED, CGNS or Exodus.
- Analyses: DC, small-signal AC, transient, noise. The equations are written in Python with symbolic derivatives.
- Results: arrays through Python, or files with `write_devices` (own format, Tecplot, VTK).
- Progress: residuals per iteration on the output. No convergence raises a Python error; with `info=True` the solver
  returns the convergence data instead, and then our code must look at it.

### 2.7 What it adds here

A **new study type** "Semiconductor device in 1-D or 2-D": current against voltage, field, carriers, capacitance of
diodes, MOS structures and simple transistors. **It adds little for the present users:** no study in
`solverstudio/core/solver_table.py` works with these equations, so it checks none of them.

### 2.8 Second solver for every output

| Output | Exact reference | Second solver |
|---|---|---|
| potential and field in equilibrium | closed form (D1) | own 1-D solver; CIDER |
| current against voltage | uniform bar (D3) | own 1-D solver; CIDER in 1-D and 2-D |
| carriers, recombination | none | own 1-D solver; CIDER |
| capacitance | none simple | own 1-D solver (change of charge); CIDER |

- **Own 1-D solver:** works. A test version of about 120 lines (Scharfetter-Gummel fluxes, full Newton, SciPy) gives
  DEVSIM's published diode currents within 0.02 % at 0.4 V and 0.5 V (table D2). It needs below one second.
- **CIDER** is inside ngspice's official Windows program ("OSDI, KLU, CIDER, OpenMP and XSPICE are included", manual
  28.2.1) and MSYS2's package; an own build needs `--enable-cider`. Traps from the manual: all physical models are off
  by default; the 2-D avalanche derivatives are incomplete (26.12.5); poor convergence for MOS capacitors (26.17.5).
- ChargeTransport.jl 1.13.0 (2026-12-16, 1-D to 3-D) would also do, but needs Julia and is AGPL
  (https://raw.githubusercontent.com/WIAS-PDELib/ChargeTransport.jl/master/README.md). Sesame of NIST is 1-D and 2-D and
  BSD; last commit 2025-08-29 (https://github.com/usnistgov/sesame/commits/master.atom).

### 2.9 Benchmarks and pass limits

Common data, taken from DEVSIM's own example so that its published numbers apply (these are round demonstration values,
**not** good silicon data): q = 1.6e-19 C, k = 1.3806503e-23 J/K, T = 300 K, permittivity 11.1 × 8.85e-14 F/cm,
intrinsic density 1e10 cm⁻³, mobilities 400 (electrons) and 200 (holes) cm²/Vs, both lifetimes 1e-8 s, Boltzmann
statistics, ohmic contacts. https://github.com/devsim/devsim/tree/main/examples/diode

**D1. Field of a p-n junction without voltage**

- Step junction, doping Na and Nd. Case A: 1e18 / 1e18 cm⁻³, 50 nm on each side. Case B: 1e17 / 1e15 cm⁻³, 0.3 µm p side
  and 3 µm n side. Mesh: 0.01 nm at the junction, growing outwards.
- Exact (my calc, integral of Poisson's equation): with VT = kT/q, ψp = −VT asinh(Na/2ni), ψn = VT asinh(Nd/2ni), the
  potential ψj at the junction follows from
  Na(ψj − ψp) + Nd(ψj − ψn) = 2 VT ni [cosh(ψp/VT) − cosh(ψn/VT)], and the field from
  Ej² = (2q/ε) {2 VT ni [cosh(ψj/VT) − cosh(ψp/VT)] + Na(ψj − ψp)}.

| Case | Built-in voltage | Field at the junction | Depletion formula 2 Vbi/W |
|---|---|---|---|
| A | 0.953719 V | 383,281 V/cm | 394,128 V/cm (+2.8 %) |
| B | 0.715290 V | 21,323.5 V/cm | 15,188.8 V/cm (−28.8 %) |

- Check (my calc): my own numerical solution comes to 383,281.8 and 21,323.6 V/cm with 800 cells on each side, and its
  error falls four times with each halving of the cells.
- **Limit:** 0.1 % for the field. **Reason:** with cells of h at the junction the first cell misses q N h/(2ε), that is
  0.02 % for case A and 0.04 % for case B. Cells of 0.1 nm would already miss 0.4 % in case B. The depletion formula, a
  frequent short cut, must fail.

**D2. Current of a silicon diode**

- 1-D, 100 nm long, junction in the middle, 1e18 / 1e18 cm⁻³, recombination after Shockley, Read and Hall with
  n1 = p1 = ni. Mesh of the example: 1 nm at the ends, 0.01 nm at the junction.
- Published result (contact "top" / contact "bot") from
  https://raw.githubusercontent.com/devsim/devsim_tests_win64/main/goldenresults/examples/diode/diode_1d.out ;
  own solver with 800 cells on each side (my calc):

| Voltage | DEVSIM, A/cm² | Own solver, A/cm² | Limit |
|---|---|---|---|
| 0.3 V | 1.593146e-05 / 1.598787e-05 | 1.592667e-05 | 1 % |
| 0.4 V | 4.487529e-04 / 4.488207e-04 | 4.487382e-04 | 0.2 % |
| 0.5 V | 1.815516e-02 / 1.815523e-02 | 1.815477e-02 | 0.1 % |

- Also required: the currents of the two contacts agree within a tenth of the limit after the solver's absolute error is
  tightened; otherwise the point is "not converged".
- **Reason:** the published run itself has a difference between its contacts of 0.35 % at 0.3 V and 0.015 % at 0.4 V.
  Between 200 and 800 cells my result moves by 0.003 % or less. Below 0.3 V rounding rules (2.4 % between the contacts
  at 0.1 V), so these points are not used.

**D3. Uniform bar**

- n-type, 1e16 cm⁻³, 10 µm long, 0.1 V. Exact (my calc): J = q (µn n + µp p) V/L = 64.000 A/cm².
- **Limit:** 0.01 %. **Reason:** field and density are constant, so the scheme is exact and only rounding remains.

### 2.10 Smallest useful first version

- **Inputs:** a 1-D stack or a 2-D rectangle, doping per region, contacts, voltage range, lifetimes, mobilities; silicon
  at 300 K only.
- **Outputs:** current against voltage, potential, field, carriers, depletion width.
- **Must be refused:** doping above 5e18 cm⁻³; breakdown; other temperatures; 3-D; points where the two contact currents
  do not agree; meshes with obtuse triangles.
- Reason for the doping limit: Boltzmann statistics fail when the doping comes near the density of states of the band,
  3.2e19 cm⁻³ for electrons and 1.8e19 cm⁻³ for holes in silicon at 300 K
  (https://www.ioffe.ru/SVA/NSM/Semicond/Si/bandstr.html; a later assessment has 3.1e19 cm⁻³ for holes, Green, J. Appl.
  Phys. 67, 2944 (1990), abstract at https://api.crossref.org/works/10.1063/1.345414). At 5e18 cm⁻³ the potential is off
  by at most 2.5 mV and the minority carriers by 10 %; at 1e19 cm⁻³ by 5.0 mV and 22 % (my calc from the Fermi integral
  with the first two values). D1 and D2 stay at 1e18 cm⁻³ or below.
- **Parts of the work:** optional package; own 1-D solver as a proper module; DEVSIM adapter; constants with sources; a
  CIDER deck for 2-D; tests D1 to D3; window.
- **Run time and memory:** my own solver needed 0.1 to 0.3 s for each mesh of D2. DEVSIM itself: NOT CONFIRMED.

### 2.11 Risks, traps, NOT CONFIRMED

- Very recent corrections: 2.13.0 "Corrected the inverse Fermi approximation coefficients and the derivative of its
  high-density expansion". Pin the version and repeat D1 to D3 at every update.
- Open issues (https://github.com/devsim/devsim/issues): #179 "numerical differences", #121 "contact issues", #122 a
  missing data set "Electrons" when the composite is viewed, #143 "Add expm1", #187 "extended precision LUSolve".
- "SuperLU is no longer available as a solver in the binary distributions" (https://devsim.net/solver.html).
- scipy-openblas32 "is not considered to have a stable ABI" (CHANGES.md). Pin that version too.
- NOT CONFIRMED: use of the pack's OpenBLAS; run time and memory; CIDER's agreement with D2 (nothing was run).

---

## 3. MuMax3

### 3.1 Verdict

**Take later, and OOMMF before it.** MuMax3 is well tested and has a ready Windows build, but it runs on NVIDIA cards
only, and NVIDIA's terms make it doubtful that we may pass on its libraries. OOMMF solves the same equations on any PC,
is in the public domain and fits the pack. If the owner wants studies of magnetic films, start with OOMMF and
offer MuMax3 as the second solver.

### 3.2 Version and maintainers

- 3.12, released 2026-04-20. Before it 3.11.1 (2025-07-10), 3.11 (2024-11-28), 3.10 (2020-08-13).
  https://github.com/mumax/3/releases
- Last commit 2026-12-08. https://github.com/mumax/3/commits/master.atom
- "developed and maintained at the DyNaMat group at Ghent University" (https://mumax.github.io/).

### 3.3 Licence

- MuMax3: GPL, "either version 3 of the License, or (at your option) any later version", with an added permission for
  "linking or combining it with NVIDIA Corporation's CUDA libraries".
  https://raw.githubusercontent.com/mumax/3/master/LICENSE
- The Windows archive carries two NVIDIA libraries, `cufft64_11.dll` and `curand64_10.dll`. NVIDIA's terms
  (https://docs.nvidia.com/cuda/eula/index.html, "Last updated: January 26, 2026") list them as distributable, with
  conditions, word for word:
  - "The distributable portions of the SDK shall only be accessed by your application."
  - "you may not distribute or sublicense the SDK as a stand-alone product."
  - "You may not use the SDK in any manner that would cause it to become subject to an open source software license."
- The word "benchmark" does not occur in that text; no limit on publishing results was found. There is no limit on
  commercial use of MuMax3 itself.
- **What follows: optional download only.** Ghent University passes on the libraries with its own application. We would
  pass them on with somebody else's. So do not put the archive into our pack. Let the program fetch it from the maker's
  server when the user asks for it, and start it as a separate program. Shipping it ourselves would need the owner's
  decision and better a lawyer's view.

### 3.4 Windows

Official archives, dated 2026-04-20, folder https://mumax.ugent.be/mumax3-binaries/ , described at
https://mumax.github.io/download.html :

| File | Download | Unpacked | Compute capability of the card |
|---|---|---|---|
| `mumax3.12_windows_cuda12.9.zip` | 291,520,255 bytes | 415,626,418 bytes | 7.5 to 12.0 |
| `mumax3.12_windows_cuda12.6.zip` | 277,835,067 bytes | 392,217,778 bytes | 5.0 to 9.0 |
| `mumax3.12_windows_cuda12.0.zip` | 167,472,316 bytes | 266,855,600 bytes | 5.0 to 9.0 |
| `mumax3.12_windows_cuda11.0.zip` | 188,208,354 bytes | not read | 5.0 to 8.0 |

- Needs "An NVIDIA GPU with at least a compute capability 5.0" and an NVIDIA driver: 527.41 or newer for the CUDA 12
  archives, 452.39 or newer for CUDA 11.0. No CUDA installation is needed.
- Own build: Go 1.22.4 (https://raw.githubusercontent.com/mumax/3/master/go.mod), CUDA up to 12.9, Visual Studio, and
  gcc for the Go part (https://raw.githubusercontent.com/mumax/3/master/README.md). The makers do it themselves
  (`deploy/deploy_windows.ps1`). Not needed. Not on conda-forge.

### 3.5 Size on disk

291.5 MB to download and 415.6 MB unpacked for current cards; 167.5 MB and 266.9 MB for the CUDA 12.0 archive. Nothing
else is needed except the driver. Sums of the archives' own directories; the largest files are `cufft64_11.dll` with
287,272,448 bytes and `curand64_10.dll` with 79,197,696 bytes.

### 3.6 Running it without a window

- Call: `mumax3 -http="" -cache "" -o out problem.mx3`. The input is a text script. `-vet` only checks the script.
- **Always give `-http=""`.** Otherwise it opens a web page service on port 35367.
- Meshes: only regular blocks of equal cells. Shapes come from formulas, pictures or a field file. No Gmsh, MED, CGNS,
  Exodus or STL mesh.
- Results: `table.txt` (time, mean magnetisation, chosen columns), fields as OVF files, `log.txt`. `mumax3-convert`
  turns fields into VTK, NumPy, CSV or JSON
  (https://raw.githubusercontent.com/mumax/3/master/cmd/mumax3-convert/main.go).
- Progress: the growing table. Stop: end the process. Errors end the program with exit code 1. Since 3.12, `Relax()` and
  `Minimize()` return whether they converged; the script must test it.
- **Privacy:** the log contains the name of the PC ("Hostname"). Never copy it into a report or an issue unfiltered.

**OOMMF for comparison** (Mike Donahue and Don Porter, NIST)

- Licence: "this software is not subject to copyright protection and is in the public domain"
  (https://math.nist.gov/oommf/software.html). May ship anywhere, with its notice.
- 2.1 alpha 4 of 12 November 2026; ready Windows archive `oommf21a4_20261112_86_x64.zip`, 45,586,138 bytes, 109 MB
  unpacked, needs Tcl/Tk 8.6 (https://math.nist.gov/oommf/software-21.html).
- conda-forge, win-64: `oommf-2.1a0-he44925c_1.conda`, 25,036,138 bytes, 2026-03-20, 77,372,129 bytes unpacked; needs
  only tk, the C runtime and the Visual C++ runtime, all in the solver pack today.
  https://api.anaconda.org/package/conda-forge/oommf
- Runs on the processor: `tclsh oommf.tcl boxsi +fg -exitondone 1 -threads 4 problem.mif`
  (https://math.nist.gov/oommf/doc/userguide21a4/userguide/OOMMF_eXtensible_Solver_Ba.html).
- Trap: "The programs communicate using localhost Internet (TCP/IP) connections" and start two helper processes that
  outlive the call for a moment (OOMMF guide, "OOMMF Architecture Overview"; port 15136). Track the processes we start,
  and never call `killoommf all`, which would also end a user's own OOMMF.

### 3.7 What it adds here

- A **new study type** "Magnetic film (micromagnetics)": hysteresis, switching in time, vortices, currents that move
  domains, in parts of a few nm to a few µm.
- **It adds little for CAD parts.** The paper gives 10 to 16 million cells for 2 GB of card memory
  (https://arxiv.org/pdf/1406.7635). With cells of 5 nm, 16 million cells are a cube of 1.26 µm (my calc). It cannot
  check the present magnetic studies (`mag3d`: FEniCSx and Elmer; `magnetics`: scikit-fem and Magpylib), which work with
  B-H curves for parts of mm to m.
- Users: makers of thin-film sensors, magnetic memory and recording heads.

### 3.8 Second solver for every output

| Output | Exact reference | Second solver |
|---|---|---|
| mean magnetisation in time | none; published curves (M1, M4) | OOMMF |
| coercive and switching field | uniform particle (M2) | OOMMF |
| energies, state of lowest energy | published values (M3) | OOMMF |
| demagnetising field | block with uniform magnetisation, below | OOMMF |

- MuMax3 and OOMMF are independent programs by different authors, but both use finite differences on regular cells. The
  exact checks are therefore needed as well.
- Other candidates: **magnum.np** 2.3.0 (2026-12-21, GPL-3, PyTorch, "either on GPU or on CPU",
  https://gitlab.com/magnum.np/magnum.np/-/raw/main/README.rst, https://pypi.org/pypi/magnumnp/json). **mumax+** 1.2.2
  (2026-10-19, https://pypi.org/pypi/mumaxplus/json) is "in development alongside" MuMax3
  (https://raw.githubusercontent.com/mumax/plus/master/README.md), so it is less independent. **Ubermag** only calls
  OOMMF or MuMax3 (https://pypi.org/pypi/ubermag/json).
- Quick exact test: a uniformly magnetised cube has the demagnetising factor 1/3. A block of 3 × 8 × 6 nm has 0.527420,
  0.201325 and 0.271255 (my calc, from the energy of the charged faces: N = [I(0) − I(c)]/(2πabc), with
  I(h) = 4∫∫(a − u)(b − v)/√(u² + v² + h²) du dv). MuMax3's own test expects 0.527108, 0.201217 and 0.271126 for it
  (https://raw.githubusercontent.com/mumax/3/master/test/demagSmall3D.mx3). Their sum is 0.99945 instead of 1. So its
  default accuracy is about 0.06 %. Limit for this test: 0.1 %.

### 3.9 Benchmarks and pass limits

NIST's µMAG standard problems, list: https://www.ctcms.nist.gov/~rdm/toc.html . Exchange length lex = √(A/Km) with
Km = µ0Ms²/2; for A = 1.3e-11 J/m and Ms = 8.0e5 A/m it is 5.686 nm (my calc).

**Problem 1 cannot serve as a check.** It is a film of 1 × 2 µm and 20 nm
(https://www.ctcms.nist.gov/~rdm/stdprob_1.html). The eight solutions that NIST published differ too much: coercive
field along the long side 2.4 to 32.9 mT, along the short side 0.1 to 9.8 mT (table picture at
https://www.ctcms.nist.gov/~rdm/std1/prob1report.html). The MuMax3 paper says the same: "Unfortunately the submitted
solutions[2] do not agree with each other, making it impossible to assert the correctness in a quantitative way."

**M1. Standard problem 4: reversal of a film in time** (https://www.ctcms.nist.gov/~rdm/std4/spec4.html)

- Film 500 × 125 × 3 nm, A = 1.3e-11 J/m, Ms = 8.0e5 A/m, no anisotropy, damping 0.02, γ = 221.1 km/(A s). Start: the
  s-state left after a field along [1,1,1] is slowly removed. At t = 0 field 1 (−24.6, 4.3, 0) mT or field 2
  (−35.5, −6.3, 0) mT. Cells 2.5 × 2.5 × 3 nm.
- Reference: first time at which the mean mx crosses zero, and the mean my at that moment, read from the published data
  files by linear interpolation (my calc). https://www.ctcms.nist.gov/~rdm/std4/results.html

| Submitted solution | Field 1: time, my | Field 2: time, my |
|---|---|---|
| OOMMF 2014, 1 nm cells | 138.42 ps, 0.7315 | 136.68 ps, −0.2198 |
| Albuquerque and others, 2 nm | 139.90 ps, 0.7321 | 138.24 ps, −0.2106 |
| d'Aquino and others, 2.5 nm | 138.49 ps, 0.7322 | 136.98 ps, −0.2182 |
| d'Aquino and others, 3.125 nm | 138.53 ps, 0.7326 | 137.06 ps, −0.2181 |

- **Limits:** field 1: 138.9 ps ± 1.5 %, my 0.732 ± 0.010. Field 2: 137.5 ps ± 1.5 %, my −0.216 ± 0.012. The two solvers
  on the same cells within 1 % in time.
- **Reason:** the published solutions spread by ±0.7 % in time; the limit is twice that. The my limit of field 2 covers
  their spread of 0.009. Values at 1 ns are not used, because the published curves differ by up to 40 % there.

**M2. Standard problem 2: coercive field of a small film** (https://www.ctcms.nist.gov/~rdm/std2/spec2.html)

- Block with length : width : thickness = 5 : 1 : 0.1, width d, field along [1,1,1], no anisotropy. Case A: d = 1 lex.
  Case B: d = 30 lex. Cells of at most 0.1 lex (A) and 0.5 lex (B); field steps of at most 0.0001 Ms.
- Reference A: a uniform particle has Hc/Ms = 0.05707 and a switching field of 0.05714 Ms (theory and OOMMF 1.1 at
  https://www.ctcms.nist.gov/~rdm/std2/results.html). My own calculation, with exact demagnetising factors 0.0218296,
  0.1152240 and 0.8629465 and following the energy minimum, gives 0.057069 and 0.057145.
- Reference B: Hc/Ms = 0.04594 (OOMMF 1.1), 0.046 (Streibl and others), 0.04558 (MagTense), same page.
- **Limits:** A: 0.05707 ± 0.0003. B: 0.0459 ± 0.0010.
- **Reason:** A: OOMMF 1.1 has 0.05704 at this size and the field step adds 0.0001. Two early submissions were 6 to 7 %
  too high (0.0600 at 3.16 lex by OOMMF 1.0, which sampled its demagnetising field at points; 0.0612 at 1 lex), so the
  test finds that kind of error. B: the three codes spread by 0.9 %; the limit is about twice that.

**M3. Standard problem 3: largest cube with one domain** (https://www.ctcms.nist.gov/~rdm/spec3.html)

- Cube with edge L, uniaxial anisotropy Ku = 0.1 Km along an edge. Find L where the "flower" state and the "vortex"
  state have the same energy. Cells: 20 and 40 along the edge.
- Reference (https://www.ctcms.nist.gov/~rdm/results3.html): L = 8.47 lex, energy 0.3027 Km (Rave, Hubert, Fabian);
  8.4687 and 0.3026, extrapolated (Martins and others; 8.4528 with 20 cells, 8.4654 with 40); 8.477 ± 0.007 (MagTense);
  8.52 (Hertel, Kronmüller).
- **Limits:** L = 8.47 ± 0.05 lex; energy 0.3026 ± 0.003 Km. **Reason:** the band holds all published values for these
  two states; 20 cells alone cost 0.2 %.

**M4. Standard problem 5: vortex pushed by a current** (https://www.ctcms.nist.gov/~rdm/std5/spec5.xhtml)

- Film 100 × 100 × 10 nm, A = 1.3e-11 J/m, Ms = 8e5 A/m, damping 0.1, γ0 = 2.211e5 m/(A s), start: relaxed vortex from
  (−y, x, 10 nm). Current with P J = 1e12 A/m² along x; ξ = 0.05, u = −72.17 m/s. Cells 2 to 2.5 nm. Run 10 ns.
- Reference: data files at https://www.ctcms.nist.gov/~rdm/std5/Porter.html (OOMMF) and
  https://www.ctcms.nist.gov/~rdm/std5/Finocchio.html ; extremes and the mean of the last 1 ns (my calc):

| Solution | Lowest mx, time | Final mx | Final my |
|---|---|---|---|
| Porter, OOMMF | −0.3518 at 0.669 ns | −0.2143 | +0.0187 |
| Finocchio and others, 2.5 nm | −0.3495 at 0.670 ns | −0.2129 | +0.0185 |
| Finocchio and others, 1.25 nm | −0.3543 at 0.669 ns | −0.2156 | +0.0187 |

- **Limits:** lowest mx −0.352 ± 0.005 at 0.669 ± 0.005 ns; final mx −0.2143 ± 0.0030, final my +0.0187 ± 0.0010.
- **Reason:** two independent codes and two cell sizes spread by ±0.7 %; the limits are about twice that.

### 3.10 Smallest useful first version

- **Inputs:** box, disc or ellipse; Ms, exchange constant, anisotropy, damping; field loop or field step; cells.
- **Outputs:** hysteresis loop with remanence and coercive field; mean magnetisation in time; energies; picture of the
  final state.
- **Must be refused:** cells larger than half the exchange length; states where neighbouring cells turn by more than 30°
  (the paper: angles "should be kept below 20-30" degrees); temperature effects; parts too large for the cells the card
  or the memory can hold, with a pointer to the normal magnet study; MuMax3 without a suitable NVIDIA card.
- **Parts of the work:** OOMMF into the pack; script writer and reader for both; process control for OOMMF's helpers;
  download on request for MuMax3; tests M1 to M4 and the block test; window with a clear statement of size limits.
- **Run time and memory:** M1 has 10,000 cells, M4 12,500 cells, M3 8,000 to 64,000 cells for several values of L. Times
  are NOT CONFIRMED. M1 to M3 must run on OOMMF alone, because the test PC of a user may have no NVIDIA card.

### 3.11 Risks, traps, NOT CONFIRMED

- Issues (https://github.com/mumax/3/issues): #420 "Improving accuracy and speed of demag kernel calculation" (open,
  fits the 0.06 % found above); #303 "Backward Euler algorithm does not seem to be correct" (open); #117 "Convolution
  self test fail" (open). Closed ones on Windows: #278 driver too old, #167 "CUDA_ERROR_UNKNOWN after wake from
  suspend", #217 crash for large sizes.
- Release notes of 3.12: "ExchCoupling and DindCoupling were 4x or 6x larger than they should be." Do not use an older
  version.
- Single precision only. Compare with limits like those above, never with rounding accuracy.
- NOT CONFIRMED: that a program may fetch the archive automatically (no rule against it was found on the page); run
  times; exit codes of OOMMF's `boxsi` (the guide says nothing, so check that the last stage is in the table); that
  OOMMF 2.1a0 runs inside the pack (only its list of needs was compared).

---

## 4. WarpX

### 4.1 Verdict

**Take later, only if the owner wants studies with charged particles or plasma.** It is a leading open code with monthly
releases, a clean licence and official Windows packages. But it adds nothing to a present study, needs nearly 1 GB in an
environment of its own, and its realistic cases run for minutes to hours. For the simplest need, electron or ion flow
between electrodes, a small own solver and the exact Child-Langmuir law are the better start.

### 4.2 Version and maintainers

- 26.12, released 2026-12-03; one release a month (26.11 on 2026-11-05, 26.10 on 2026-10-04).
  https://github.com/BLAST-WarpX/warpx/releases
- Last commit 2026-12-24. https://github.com/BLAST-WarpX/warpx/commits/development.atom
- Copyright of the University of California through Lawrence Berkeley National Laboratory; "WarpX is hosted by the High
  Performance Software Foundation (HPSF)". https://raw.githubusercontent.com/BLAST-WarpX/warpx/development/README.md

### 4.3 Licence

- BSD-3-Clause-LBNL: https://raw.githubusercontent.com/BLAST-WarpX/warpx/development/LICENSE.txt . It is the BSD licence
  with one more paragraph on "Enhancements" that people give back to the laboratory. No limit on commercial use or on
  benchmarks was found in it.
- Parts of the conda environment (licence fields of the conda-forge packages): AMReX and pyAMReX BSD-3, FFTW
  GPL-2.0-or-later, openPMD-api LGPL-3.0-or-later, ADIOS2 Apache-2.0, HDF5 BSD-3, BLAS++/LAPACK++ BSD-3, OpenBLAS BSD,
  LLVM OpenMP Apache-2.0 WITH LLVM-exception, Microsoft runtime. No MPI and no MKL in the variant chosen here.
- **What follows: optional download**, as separate programs in an environment of its own. All parts may be passed on
  with their licence texts, so a pack of ours would be allowed; its size is the reason against the main installer.

### 4.4 Windows

- **Yes, on conda-forge** (https://api.anaconda.org/package/conda-forge/warpx), files of 2026-12-05:
  `warpx-26.12-np2py313hb982799_0.conda` 65,422,422 bytes (Python 3.13), `warpx-26.12-np2py312hc031863_0.conda`
  65,426,444 bytes (3.12), `warpx-26.12-np2py311h271d0c8_0.conda` 65,405,993 bytes (3.11), and one for Python 3.14.
  Serial build with OpenMP threads.
- The recipe runs the programs and the Python interface on Windows as a test:
  https://raw.githubusercontent.com/conda-forge/warpx-feedstock/main/recipe/test.bat
- Processor: needs AVX2 (the package asks for `_x86_64-microarch-level >=3`). Graphics cards: "The warpx package on
  conda-forge does not yet provide GPU support." (https://warpx.readthedocs.io/en/latest/install/users.html).

### 4.5 Size on disk

- WarpX alone 232.7 MB. With everything it needs: 68 packages, 192.2 MB download, 961.5 MB on disk (my calc: newest
  matching package of each kind without MPI; unpacked sizes are the sums of the packages' own file lists). Largest
  others: openPMD-api 128.4 MB, pyAMReX 85.1, ADIOS2 83.6, Python 63.3, SciPy 60.4, ICU 60.2, AMReX 52.5, OpenSSL 48.6.
- **It needs an environment of its own.** openPMD-api 0.17.1 asks for HDF5 2.1.0 or newer. DOLFINx and h5py in the pack
  ask for HDF5 1.14.6, and DOLFINx for the build with Intel MPI.

### 4.6 Running it without a window

- Call: `warpx.1d.NOMPI.OMP.DP.PDP.OPMD.FFT.EB.QED.exe inputs max_step=1000`, with programs of the same kind for 2-D,
  3-D and round geometry; or a Python script with the PICMI interface.
- Input: a text file of names and values (https://warpx.readthedocs.io/en/latest/usage/parameters.html). Grid: regular
  blocks. Electrodes come from a formula or from an **STL file**, so CAD parts can be used. No Gmsh, MED, CGNS or
  Exodus.
- Results: openPMD files (HDF5 or ADIOS2) or AMReX plot files, plus tables of reduced data. HDF5 can be read with h5py
  in this program.
- Progress: one line for each step on the output. Stop: "WarpX can handle Unix (Linux/macOS) process signals."; on
  Windows a clean stop is NOT CONFIRMED, so end the process. Exit codes on Windows: NOT CONFIRMED.
- **Always set `amrex.abort_on_unused_inputs = 1`.** The default is 0, and then a misspelled name is ignored.

### 4.7 What it adds here

A **new study type** "Charged particles and plasma": electron and ion guns, vacuum tubes, ion thrusters, plasma
discharges. **It adds nothing to the present studies**: OpenMC and Geant4 follow particles through matter without the
field of the particles themselves, and no other study contains a plasma. Users: makers of ion sources, thrusters, X-ray
tubes and plasma machines.

### 4.8 Second solver for every output

| Output | Exact reference | Second solver |
|---|---|---|
| plasma waves, field energy | Langmuir wave (W1) | own 1-D particle code |
| current and potential between electrodes | Child-Langmuir law (W2) | own 1-D particle code; IBSimu for 2-D and 3-D |
| density, temperature, power of a discharge | five published codes (W3) | eduPIC, adapted |

- **eduPIC** (GPL-3.0; C, C++, Rust; 1-D radio-frequency discharges; last commit 2021-11-23, from
  https://github.com/donkozoltan/eduPIC/commits/main.atom).
  https://raw.githubusercontent.com/donkozoltan/eduPIC/main/README.md . It is source code only, small, to be compiled.
- **IBSimu** ("Solid geometry definition using 2D DXF files, 3D STL files", "GNU General Public Licence", "usable in
  Linux and Windows"; C++ library, last package 26 October 2023). https://ibsimu.sourceforge.net/ . Windows needs an own
  build.
- ImpactX comes from the same laboratory
  (https://raw.githubusercontent.com/BLAST-ImpactX/impactx/development/README.md), so it is not independent. Smilei and
  EPOCH are not on conda-forge (404 for `smilei` and `epoch`).

### 4.9 Benchmarks and pass limits

**W1. Langmuir wave** (https://warpx.readthedocs.io/en/latest/usage/examples/langmuir/README.html)

- 1-D, periodic, z from −20 to 20 µm, 128 cells; electrons and positrons with 2e24 m⁻³ each, 2 particles of each kind in
  a cell; velocity wave of strength ε = 0.01 with 2 periods in the box; time step 0.8 dz/c.
- Exact: Ez = ε (me c² k/e) sin(kz) sin(ωp t), ωp² = n e²/(ε0 me) with n = 4e24 m⁻³. Values (my calc): amplitude
  1.60535e9 V/m, period 55.688 fs, time step 0.83391 fs.
- **Limits:** field error below 5 % of the amplitude everywhere after 80 steps; period within 1 % over five periods.
- **Reason:** 5 % is WarpX's own limit for this case. The time scheme shifts the phase by only 0.003 rad in 80 steps (my
  calc), so 1 % for the period is safe and finds a wrong density or charge.

**W2. Ion current between two plates (Child-Langmuir)**
(https://warpx.readthedocs.io/en/latest/usage/examples/pierce_diode/README.html)

- 1-D, gap 8 cm, 93 kV, singly charged ions of mass 39 u, 128 cells, time step 0.4 dz/v with v = 6.7835e5 m/s, 5000
  steps (5.2 transit times, my calc), current fed in at the emitter equal to the law.
- Exact: J = (4/9) ε0 √(2e/m) V^1.5/d² = 38.790 A/m² (my calc; the page gives 38.79); potential V (z/d)^(4/3); field at
  the collector 4V/(3d) = 1.550 MV/m, at the emitter zero.
- **Limits:** current at the collector within 2 %; potential within 1 % of 93 kV everywhere; field at the emitter below
  0.2 V/d; field at the collector within 2 %.
- **Reason:** the potential alone proves little: with 90 % of the current, the value in mid-gap changes only from 0.397
  V to 0.410 V, but the emitter field rises from 0 to 0.27 V/d (my calc from φ'' = (4/9) κ φ^(−1/2)). An emitter field
  below 0.2 V/d means at least about 95 % of the law. WarpX's own check allows 20 % for current and potential.

**W3. Helium discharge at 13.56 MHz, case 1 of Turner and others** (Phys. Plasmas 20, 013507 (2013),
https://arxiv.org/pdf/1211.5246)

- Two plates 6.7 cm apart, helium of 300 K with 9.64e20 m⁻³, voltage amplitude 450 V. Start: 2.56e14 m⁻³ electrons
  (30,000 K) and ions, 512 particles in a cell, 128 cells, 400 steps for each radio period, 512,000 steps, mean of the
  last 32 periods for the results. Cross sections: the set named in the paper.
- Reference: ion density in mid-gap 0.140e15 m⁻³, electron temperature 9.36 eV, power to the electrons 34.3 W/m², to the
  ions 90.6 W/m², ion current 0.219 A/m². Five independent codes; "Any remaining errors affect the results
  systematically by appreciably less than 1 %."
- **Limits:** density, temperature and ion current within 3 %, both powers within 5 %, with exactly these numerical
  settings. **Reason:** the codes agree better than 1 % with the same settings; the reference is printed with three
  digits only (0.140: ±0.4 %) and one run scatters. Other settings are not comparable: the paper finds that the base
  case differs from the fully refined one by "a few percent".
- WarpX's own short version (32 cells, 256 particles, 320 periods) has a limit of 9 %. Good as a daily smoke test, not
  as proof.

### 4.10 Smallest useful first version

- **Inputs:** two electrodes (plates, or round parts from STL), voltage, particle kind, emission without limit; 1-D and
  round 2-D geometry.
- **Outputs:** current, potential, field, paths of the particles, energy at the collector.
- **Must be refused:** fewer than two cells in a Debye length and time steps above 0.2/ωp (the four published cases have
  2.1 to 3.7 cells and at most 0.15/ωp); gas collisions; magnetic fields made by the current itself; speeds above 10 %
  of light in the first version (the mass then grows by 0.5 %, my calc); runs that would exceed the memory.
- **Parts of the work:** own 1-D particle code; environment with 68 packages as an optional download; input writer and
  HDF5 reader; tests W1 and W2; window. W3 only with a second stage for discharges.
- **Run time and memory:** W1 has 128 cells and 512 particles, W2 128 cells and about 2,000 ions. W3 with the paper's
  31,900 particles in the steady state needs 1.6e10 particle steps (my calc). Case 4 of the paper has 990 times more and
  took "approximately six hours" with its two fastest codes, so case 1 is a matter of minutes with a good code. WarpX's
  own speed on Windows: NOT CONFIRMED.

### 4.11 Risks, traps, NOT CONFIRMED

- Open issues (https://github.com/BLAST-WarpX/warpx/issues): #7165 "Inconsistent potential and axial electric field in
  RZ vs 3D embedded-boundary simulation" and #6858, a false field beside curved electrodes in round geometry. Both hit
  exactly the guns that a CAD user would model.
- More open issues: #7149, an external magnetic field from a file is silently zero in one case; #7461, a wrong time
  average at the end of a run; #7626, about 24 times slower in one round-geometry case because of very small numbers;
  #6406, Visual Studio 2026 cannot compile it.
- Monthly releases: pin the version, and repeat W1 and W2 at every update.
- The STL electrodes are cut into regular cells, so sharp emitter edges are smeared.
- NOT CONFIRMED: clean stop and exit codes on Windows; licence of the cross-section data
  (https://github.com/BLAST-WarpX/warpx-data); memory and speed; whether the environment can be made smaller without the
  Python part.

---

## 5. Sources that could not be read, and what was not checked

- https://www.gnu.org : no connection in several tries on 2026-12-24 and 2026-12-25. For the question whether the
  Educational Community License 2.0 fits GPL-3.0, SPDX and Wikipedia were used instead (section 1.3).
- https://api.github.com : request limit reached. Release pages, commit feeds and raw files were used instead.
- https://mumax.github.io/convert.html : 404. The source of the converter was read instead.
- Not checked, because nothing was run: every run time, memory need and exit code; the agreement of any solver with any
  limit above; whether the listed programs start on a clean Windows PC.
- Licence conclusions here are a careful reading, not legal advice.
