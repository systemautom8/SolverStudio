# Research: flutter - transient fluid-structure interaction on the Turek-Hron benchmark (close-out B14, 2026-12-14)

Plan row B14: "Flutter (flow-driven vibration, transient coupling) | Turek-Hron FSI benchmark (published amplitude and
frequency)". Every quote below was read from the URL given on 2026-12-14 (nothing from archives; pages that refused
automated reading were dropped - see section 7).

## 1. The benchmark (definition)

Source: the benchmark authors' own pages at TU Dortmund (Lehrstuhl III, FeatFlow), "Numerical Benchmarking of
fluid-structure Interaction between an elastic Object and laminar incompressible Flow".
Definitions: https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_definitions.html

Geometry (table "geometry parameters | value [m]"):
> channel length | L | 2.5 ; channel width | H | 0.41 ; cylinder center position | C | (0.2,0.2) ;
> cylinder radius | r | 0.05 ; elastic structure length | l | 0.35 ; elastic structure thickness | h | 0.02 ;
> reference point (at t=0) | A | (0.6,0.2) ; reference point | B | (0.2,0.2)

> "The elastic structure bar has length l=0.35 and height h=0.02, the right bottom corner is positioned at (0.6,0.19),
> and the left end is fully attached to the fixed cylinder."

> "The setting is intentionally non-symmetric (see [TurekSchaefer1996]) to prevent the dependence of the onset of any
> possible oscillation on the precision of the computation."

Fluid (formula images, transcribed symbol by symbol):
> rho^f dv^f/dt + rho^f (grad v^f) v^f = div sigma^f ,  div v^f = 0  in Omega^f_t ;
> sigma^f = - p^f I + rho^f nu^f (grad v^f + grad v^f^T)

Structure:
> "The material is specified by giving the Cauchy stress tensor sigma^s (the 2nd Piola-Kirchhoff stress tensor is
> then given by S^s = J F^-1 sigma^s F^-T) by the following constitutive law for the St. Venant-Kirchhoff material
> (E = 1/2 (F^T F - I))"  sigma^s = 1/J F (lambda^s (tr E) I + 2 mu^s E) F^T ,  S^s = lambda^s (tr E) I + 2 mu^s E
> nu^s = lambda^s / (2 (lambda^s + mu^s)) ,  mu^s = E / (2 (1 + nu^s)) ,  lambda^s = nu^s E / ((1 + nu^s)(1 - 2 nu^s))

Interface:
> sigma^f n = sigma^s n ,  v^f = v^s  on Gamma^0_t ; "This implies the no-slip condition for the flow, and that the
> forces on the interface are in balance."

Boundary and initial conditions:
> "A parabolic velocity profile is prescribed at the left channel inflow"
> v^f(0,y) = 1.5 Ubar y (H-y) / (H/2)^2 = 1.5 Ubar 4.0/0.1681 y (0.41-y)
> "such that the mean inflow velocity is Ubar and the maximum of the inflow velocity profile is 1.5 Ubar."
> "The outflow condition can be chosen by the user, for example stress free or do nothing conditions."
> "While this value could be arbitrarily set in the incompressible case, in the case of compressible structure this
> will have influence on the stress and consequently the deformation of the solid. In this proposal, we set the
> reference pressure at the outflow to have zero mean value."
> "The no-slip condition is prescribed for the fluid on the other boundary parts. i.e. top and bottom wall, circle and
> fluid-structure interface"
> "Suggested starting procedure for the non-steady tests is to use a smooth increase of the velocity profile in time"
> v^f(t,0,y) = v^f(0,y) (1 - cos(pi/2 t)) / 2 if t < 2.0 ; v^f(0,y) otherwise

Parameters of the three FSI tests (https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_fsi_tests.html,
table "Parameter settings for the full FSI benchmarks"):
> rho^s [10^3 kg/m^3] | 1 | 10 | 1 ; nu^s | 0.4 | 0.4 | 0.4 ; mu^s [10^6 kg/(m s^2)] | 0.5 | 0.5 | 2.0 ;
> rho^f [10^3 kg/m^3] | 1 | 1 | 1 ; nu^f [10^-3 m^2/s] | 1 | 1 | 1 ; Ubar [m/s] | 0.2 | 1 | 2
> beta = rho^s/rho^f | 1 | 10 | 1 ; Ae = E^s/(rho^f Ubar^2) | 3.5 x 10^4 | 1.4 x 10^3 | 1.4 x 10^3 ;
> Re = Ubar d / nu^f | 20 | 100 | 200
> "FSI1 is resulting in a steady state solution, while the other two tests (FSI2, FSI3) result in periodic solutions
> and correspond to the final benchmark settings."

So lambda^s = 2 mu^s nu^s / (1 - 2 nu^s) = 4 mu^s: 2.0e6 Pa (FSI1, FSI2), 8.0e6 Pa (FSI3); E^s = 2 mu^s (1 + nu^s) =
1.4e6 / 5.6e6 Pa (the "Ae" row: 1.4e6 / (1000 x 0.2^2) = 3.5e4 checks). The structure is a 2-D continuum: plane
strain (no thickness direction is defined, and the 2-D St. Venant-Kirchhoff law above is used as it stands).

## 2. Quantities for comparison

https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_quantities.html
> "Forces exerted by the fluid on the whole submerged body, i.e. lift and drag forces acting on the cylinder and the
> beam structure together"  (F_D, F_L) = int_S sigma n dS
> "where S = S_1 u S_2 (see Figure) denotes the part of the circle being in contact with the fluid (i.e. S_1) plus part
> of the boundary of the beam structure being in contact with the fluid (i.e. S_2)"
> "That means that, up to numerical effects, all proposed evaluations will lead (asymptotically) to the same results."
> "The mean value and amplitude are computed from the last period of the oscillations by taking the maximum and minimum
> values, then the mean value is taken as average of the min/max values, and the amplitude is the difference of the
> max/min from the mean:"  mean = 1/2 (max + min) ,  amplitude = 1/2 (max - min)
> "The frequency of the oscillations can be computed either from the period time T as frequency = 1/T or by using
> fourier analysis on the periodic data and taking the lowest significant frequency present in the spectrum."

The forces are per unit depth (2-D), in N/m.

## 3. Published reference values

### 3.1 FSI1 (steady), FSI2 and FSI3 (periodic)
https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_fsi_tests.html
(columns: level | nel | ndof | ux(A) | uy(A) | drag | lift; periodic values "mean ± amplitude [frequency]")

Results for FSI1:
> | 2+0 | 992 | 19488 | 2.287080e-05 | 8.193038e-04 | 1.427359e+01 | 7.617550e-01
> | 3+0 | 3968 | 76672 | 2.277423e-05 | 8.204231e-04 | 1.429177e+01 | 7.630484e-01
> | 4+0 | 15872 | 304128 | 2.273175e-05 | 8.207084e-04 | 1.429484e+01 | 7.635608e-01
> | 5+0 | 63488 | 1211392 | 2.271553e-05 | 8.208126e-04 | 1.429486e+01 | 7.636992e-01
> | 6+0 | 253952 | 4835328 | 2.270838e-05 | 8.208548e-04 | 1.429451e+01 | 7.637359e-01
> | 7+0 | 1015808 | 19320832 | 2.270493e-05 | 8.208773e-04 | 1.429426e+01 | 7.637460e-01

Results for FSI2 with timestep Δ=0.02:
> | 2+0 | 992 | 19488 | -1.402e-2 ± 1.203e-2 [3.85] | 1.25e-3 ± 7.93e-2 [1.93] | 2.1010e+2 ± 7.262e+1 [3.85] | 2.5e-1 ± 2.279e+2 [1.93]
> | 3+0 | 3968 | 76672 | -1.454e-2 ± 1.250e-2 [3.86] | 1.25e-3 ± 8.07e-2 [1.93] | 2.1306e+2 ± 7.576e+1 [3.86] | 8.5e-1 ± 2.344e+2 [1.93]
> | 4+0 | 15872 | 304128 | -1.487e-2 ± 1.273e-2 [3.86] | 1.24e-3 ± 8.17e-2 [1.93] | 2.1283e+2 ± 7.589e+1 [3.86] | 9.2e-1 ± 2.343e+2 [1.93]

Results for FSI2 with timestep Δ=0.01:
> | 2+0 | 992 | 19488 | -1.401e-2 ± 1.204e-2 [3.86] | 1.25e-3 ± 7.93e-2 [1.93] | 2.1009e+2 ± 7.282e+1 [3.86] | 5.2e-1 ± 2.286e+2 [1.93]
> | 3+0 | 3968 | 76672 | -1.454e-2 ± 1.248e-2 [3.86] | 1.25e-3 ± 8.07e-2 [1.93] | 2.1306e+2 ± 7.576e+1 [3.86] | 8.5e-1 ± 2.344e+2 [1.93]
> | 4+0 | 15872 | 304128 | -1.487e-2 ± 1.273e-2 [3.86] | 1.24e-3 ± 8.17e-2 [1.93] | 2.1518e+2 ± 7.778e+1 [3.86] | 8.7e-1 ± 2.380e+2 [1.93]

Results for FSI2 with timestep Δ=0.0005:
> | 2+0 | 992 | 19488 | -1.401e-2 ± 1.204e-2 [3.86] | 1.28e-3 ± 7.92e-2 [1.93] | 2.1014e+2 ± 7.286e+1 [3.86] | 4.9e-1 ± 2.287e+2 [1.93]
> | 3+0 | 3968 | 76672 | -1.448e-2 ± 1.245e-2 [3.86] | 1.24e-3 ± 8.07e-2 [1.93] | 2.1305e+2 ± 7.574e+1 [3.86] | 8.4e-1 ± 2.348e+2 [1.93]
> | 4+0 | 15872 | 304128 | -1.485e-2 ± 1.270e-2 [3.86] | 1.30e-3 ± 8.16e-2 [1.93] | 2.1506e+2 ± 7.765e+1 [3.86] | 6.1e-1 ± 2.378e+2 [1.93]

Results for FSI3 with timestep Δ=0.001:
> | 2+0 | 992 | 19488 | -3.02e-3 ± 2.83e-3 [10.75] | 1.41e-3 ± 3.547e-2 [5.37] | 4.582e+2 ± 2.832e+1 [10.75] | 2.41 ± 1.4558e+2 [5.37]
> | 3+0 | 3968 | 76672 | -2.78e-3 ± 2.62e-3 [10.93] | 1.44e-3 ± 3.436e-2 [5.46] | 4.591e+2 ± 2.663e+1 [10.93] | 2.41 ± 1.5126e+2 [5.46]
> | 4+0 | 15872 | 304128 | -2.86e-3 ± 2.70e-3 [10.95] | 1.45e-3 ± 3.493e-2 [5.47] | 4.602e+2 ± 2.765e+1 [10.95] | 2.47 ± 1.5487e+2 [5.47]

Results for FSI3 with timestep Δ=0.0005:
> | 2+0 | 992 | 19488 | -3.02e-3 ± 2.85e-3 [10.75] | 1.42e-3 ± 3.563e-2 [5.37] | 4.587e+2 ± 2.878e+1 [10.75] | 2.23 ± 1.4602e+2 [5.37]
> | 3+0 | 3968 | 76672 | -2.78e-3 ± 2.62e-3 [10.92] | 1.44e-3 ± 3.435e-2 [5.46] | 4.591e+2 ± 2.662e+1 [10.92] | 2.39 ± 1.5068e+2 [5.46]
> | 4+0 | 15872 | 304128 | -2.86e-3 ± 2.70e-3 [10.92] | 1.45e-3 ± 3.490e-2 [5.46] | 4.602e+2 ± 2.747e+1 [10.92] | 2.37 ± 1.5375e+2 [5.46]

Results for FSI3 with timestep Δ=0.00025:
> | 2+0 | 992 | 19488 | -3.02e-3 ± 2.85e-3 [10.74] | 1.32e-3 ± 3.573e-2 [5.36] | 4.587e+2 ± 2.880e+1 [10.74] | 2.23 ± 1.4600e+2 [5.33]
> | 3+0 | 3968 | 76672 | -2.77e-3 ± 2.61e-3 [10.93] | 1.43e-3 ± 3.443e-2 [5.46] | 4.591e+2 ± 2.650e+1 [10.93] | 2.36 ± 1.4991e+2 [5.46]
> | 4+0 | 15872 | 304128 | -2.88e-3 ± 2.72e-3 [10.93] | 1.47e-3 ± 3.499e-2 [5.46] | 4.605e+2 ± 2.774e+1 [10.93] | 2.50 ± 1.5391e+2 [5.46]

The page does not say what the bracket is; it is the frequency in Hz (section 2: "mean value, amplitude and frequency";
the lift / uy bracket is half the drag / ux one, as for a flag whose drag peaks twice per transverse cycle). The
2006 proposal's own values (Turek & Hron, in Bungartz & Schaefer (eds.), Fluid-Structure Interaction, LNCSE 53,
Springer 2006, pp. 371-385) are not open; an open documentation page quotes its FSI3 row as "[TurekHron]:
-2.69 ± 2.53 [10.9] | 1.48 ± 34.38 [5.3] | 457.3 ± 22.66 [10.9] | 2.22 ± 149.78 [5.3]" next to the authors' later
"[TurekHron2]: -2.88 ± 2.72 [10.9] | 1.47 ± 34.99 [5.5] | 460.5 ± 27.74 [10.9] | 2.50 ± 153.91 [5.5]" and five other
groups (Feel++ toolbox documentation, Table 3 "Results for FSI3",
https://feelpp.github.io/toolbox/toolboxes/latest/fsi/TurekHron/index.html). That table shows how far careful
computations scatter: drag amplitude 22.66 - 40.50, lift amplitude 147.5 - 188.7 (216.21 for one), uy amplitude
34.38 - 42.50 (x 1e-3), frequency 5.1 - 5.5.

### 3.2 The authors' reference histories (data files)
https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_reference.html
> "The listed files contain reference data. FSI2 and FSI3 are different parameter sets and Δt is the time step value."
> column | quantity: 1 time ; 5 drag on beam ; 6 lift on beam ; 7 drag on cylinder ; 8 lift on cylinder ;
> 11 Ux (x-displacement of point A) ; 12 Uy (y-displacement of point A)
> plot "file.point" u ($1):($5+$7) w l title 'fsi2'      (drag = beam + cylinder; lift: $6+$8)
Files: .../media/fsi/data/fsi2/0p0005/ref_fsi2.point (t = 10.0 - 14.62 s, Δt 0.0005) and
.../media/fsi/data/fsi3/0p00025/ref_fsi3.point (t = 5.0 - 6.44 s, Δt 0.00025). SolverStudio's own evaluation
(`flutter.periodic`: max / min over the last full swing of the flap, between two upward crossings of the mid-range
with hysteresis; frequency = 1 / mean of the last three periods) applied to those files gives the table (level 4,
smallest step) as follows (tests/check_flutter_rules.py E, limits 1 % and 2 %):

| | ux mean | ux ampl. | uy ampl. | uy freq. | drag mean | drag ampl. | lift ampl. | lift freq. |
|---|---|---|---|---|---|---|---|---|
| FSI2 | +0.02 % | +0.13 % | +0.07 % | +0.03 % | 0.00 % | -0.14 % | -0.30 % | +0.03 % |
| FSI3 | -0.51 % | -0.61 % | -0.21 % | +0.25 % | -0.05 % | -1.11 % | -0.31 % | +0.27 % |

Corrected 2026-12-25: drag and ux swing twice in one swing of the flap, and the two halves differ, for the cylinder
stands off the middle of the channel. Until then the evaluation took one half for the period: FSI2's drag amplitude
came out 4.8 % low, ux 1.3 % off, FSI3's drag amplitude 6 % and ux 5 % off, which this page blamed on the period the
table was taken from. The drag also carries a time-step-scale ripple (beam drag 31.50, 32.41, 31.48, 30.80 at four
successive steps of the FSI2 file): from swing to swing its amplitude varies by 0.9 % (FSI2) and 1.5 % (FSI3) in the
files themselves.

### 3.3 The partial tests (each half alone) - used to check each solver's fluid and structure separately
CFD tests (https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_cfd_tests.html):
> "Taking the flag as a rigid object, we perform 3 subtests focusing on the fluid dynamics part of the problem."
> CFD1: rho^f 1 [10^3 kg/m^3], nu^f 1 [10^-3 m^2/s], U 0.2 m/s, Re 20.
> Results for CFD1 (level | nel | ndof | drag | lift): | 6+0 | 589824 | 11225600 | 1.42929 × 10+01 | 1.11905 × 10+00
> (| 2+0 | 2304 | 44960 | 1.42730 × 10+01 | 1.11692 × 10+00 ; | 4+0 | 36864 | 705152 | 1.42919 × 10+01 | 1.11896 × 10+00)

CSM tests (https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_csm_tests.html):
> "adding the gravitational force only(!) on the structural part, g=(0,g)" ... "the tests CSM1 and CSM2 are the steady
> state solutions"; CSM1: rho^s 1 [10^3 kg/m^3], nu^s 0.4, mu^s 0.5 [10^6 kg/(m s^2)], g 2 m/s^2 (downwards in the
> figures: the results are negative).
> Results for CSM1 (level | nel | ndof | ux of A [ × 10-3] | uy of A [ × 10-3 ]):
> | 4+3 | 13148 | 251448 | -7.18777 | -66.1029 ; | 5+1 | 22772 | 435776 | -7.18767 | -66.1023
> (| 2+0 | 320 | 6468 | -7.17301 | -66.0263)

### 3.4 The dynamic partial tests (added 2026-12-14 to locate a partitioned-coupling error; quoted from the same pages)
> "Results for CFD3" ... "Δt=0.005" ... | 4+0 | 36864 | 705152 | 439.45 ± 5.6183 [4.3956] | -11.893 ± 437.81 [4.3956]
> (| 1+0 | 576 | 11536 | 416.83 ± 3.4023 [4.3956] | -23.897 ± 346.72 [4.3956] ; | 2+0 | 2304 | 44960 | 437.41 ± 5.5856
> [4.3956] | -12.673 ± 434.74 [4.3956])   (columns: drag | lift)
> "The CSM3 test is computed as a time dependent case starting from the undeformed configuration"; "Results for CSM3
> with timesteps Δt=0.02, 0.01, 0.005": the Δt = 0.005 block, | 4+0 | 5120 | 98820 | -14.305 ± 14.305 [1.0995] |
> -63.607 ± 65.160 [1.0995]   (columns: ux of A [ × 10-3] | uy of A [ × 10-3]; Δt = 0.01: -14.645 ± 14.650 [1.0978] |
> -64.766 ± 64.948 [1.0978])

## 4. What tests/bench_flutter.py scores, and its tolerances (fixed 2026-12-14 before any solver run)

Reference row per case = the finest published row: FSI1 level 7+0; FSI2 level 4+0 with Δt = 0.0005; FSI3 level 4+0
with Δt = 0.00025; CFD1 level 6+0; CSM1 level 5+1. Each solver is scored against the reference on every output
below; two solvers "agree" on an output when they are within the same tolerance of each other (|a - b| <= tol x
|reference|).

| case | output | reference | tolerance | why this width |
|---|---|---|---|---|
| CSM1 | ux(A), uy(A) | -7.18767e-3, -66.1023e-3 m | 3 % | the structure alone; levels 2 - 5 within 0.2 % |
| CFD1 | drag, lift | 14.2929, 1.11905 N/m | 3 %, 5 % | levels 2 - 6 within 0.2 %; lift is a small difference of large forces |
| FSI1 | ux(A) | 2.270493e-5 m | 5 % | levels within 0.7 %; ux is the flap's small axial strain: the outflow pressure level alone moves it by ~8 % (estimate in section 6) |
| FSI1 | uy(A) | 8.208773e-4 m | 3 % | levels within 0.2 % |
| FSI1 | drag | 14.29426 N/m | 3 % | levels within 0.15 % |
| FSI1 | lift | 0.7637460 N/m | 5 % | levels within 0.3 %; small difference of large forces |
| FSI2 | uy(A) amplitude | 8.16e-2 m | 5 % | levels 2 - 4: 7.92 - 8.17 (3 %) |
| FSI2 | frequency of uy(A) / lift | 1.93 Hz | 3 % | every level and step 1.93 |
| FSI2 | ux(A) mean, amplitude | -1.485e-2, 1.270e-2 m | 10 % | levels: -1.401 .. -1.487 and 1.203 .. 1.273 (6 %) |
| FSI2 | drag mean | 215.06 N/m | 5 % | levels / steps: 210.1 - 215.2 (2.4 %) |
| FSI2 | drag amplitude | 77.65 N/m | 15 % | levels / steps: 72.6 - 77.8 (7 %); the authors' own file gives 77.5 over its last full swing (74.8 over half a swing, the rule until 2026-12-25: section 3.2) |
| FSI2 | lift amplitude | 237.8 N/m | 10 % | levels: 227.9 - 238.0 (4.4 %) |
| FSI3 | uy(A) amplitude | 3.499e-2 m | 5 % | levels: 3.435 - 3.573 (4 %) |
| FSI3 | frequency of uy(A) / lift | 5.46 Hz | 3 % | levels: 5.33 - 5.47 (2.4 %) |
| FSI3 | ux(A) mean, amplitude | -2.88e-3, 2.72e-3 m | 15 % | levels: -2.77 .. -3.02 and 2.61 .. 2.85 (9 %); file 6.5 % off |
| FSI3 | drag mean | 460.5 N/m | 5 % | levels: 458.2 - 460.5 |
| FSI3 | drag amplitude | 27.74 N/m | 20 % | levels: 26.50 - 28.80 (8 %); other groups 22.66 - 40.50 |
| FSI3 | lift amplitude | 153.91 N/m | 10 % | levels: 145.6 - 154.9 (6 %); other groups up to 188.7 |
| CSM3 (added later, fixed before its first run) | uy mean, amplitude | -63.607e-3, 65.160e-3 m | 3 % | levels and steps within 1.9 % |
| CSM3 | ux mean, amplitude | -14.305e-3, 14.305e-3 m | 5 % | steps 0.02 - 0.005: 2.4 % |
| CSM3 | frequency | 1.0995 Hz | 2 % | 1.0956 - 1.0995 |
| CFD3 (added later, fixed before its first run) | drag mean | 439.45 N/m | 5 % | levels 2 - 4 within 0.5 % |
| CFD3 | drag amplitude | 5.6183 N/m | 30 % | a small ripple on 439 N/m: levels 1 - 4: 3.40 - 5.62 |
| CFD3 | lift amplitude, frequency | 437.81 N/m, 4.3956 Hz | 10 %, 3 % | levels 2 - 4: 434.7 - 437.8; 4.3825 - 4.3956 |

Shown but not scored (they are near zero, a relative tolerance means nothing): uy(A) mean, lift mean; the drag and ux
frequencies (twice the transverse frequency) are shown as a check.

## 5. The two solvers, and why they are independent

### 5.1 FEniCSx (DOLFINx 0.11, Windows solver pack): monolithic ALE, written for this study
One system for fluid velocity v, displacement u and pressure p on one mesh (the fluid's displacement is the mesh
motion); Taylor-Hood P2 / P1 for the fluid, P2 displacement; the fluid in ALE form on the reference mesh, the
structure total-Lagrangian St. Venant-Kirchhoff, the mesh motion a harmonic extension stiffened by 1/J; Newton with
the exact Jacobian (UFL derivative); time: the theta scheme with theta = 1/2 + dt ("time-shifted Crank-Nicolson";
since 2026-12-25 the shift is held between 0.05 and 0.1 x the step in the flow's own time, D / U: the published cases
keep theirs, and a flap ten times slower no longer gets ten times the damping, `flutter.time_weight`).
Precedents for exactly this discretisation:
- turtleFSI (Bergersen et al., J. Open Source Software 5(50), 2089, 2020, CC BY 4.0,
  https://www.theoj.org/joss-papers/joss.02089/10.21105.joss.02089.pdf):
  > "The turtleFSI solver relies on a fully monolithic approach in the classical arbitrary Lagrangian-Eulerian
  > formulation, and we used the generalized theta scheme for temporal discretization and P2P1P2 elements for
  > velocity, pressure, and displacement, respectively."
  > "The solver's validity was confirmed using the classical Turek Flag benchmark case (Turek & Hron, 2006) with a
  > good agreement - including a diverged numerical solution for long term evolution under certain conditions, as
  > expected."
- T. Wick's deal.II code for FSI 1-3 (https://github.com/tommeswick/fsi, step-fsi.cc and step-fsi.prm, read
  2026-12-14):
  > `else if (time_stepping_scheme == "CN_shifted")` / `theta = 0.5 + timestep;`
  > `local_rhs(i) -= (alpha_u/J * scalar_product(grad_u, phi_i_grads_u)` (harmonic mesh motion scaled by 1/J)
  > `set alpha_u = 1.0e-8`
  > `# FSI 2: <= 1.0e-2 (non-stationary);` `# FSI 3: <= 1.0e-3 (non-stationary)`
  > `# FSI 2: 1500, T= 15  (timestep == 1.0e-2);` `# FSI 3: 10000, T= 10 (timestep == 1.0e-3)`
  (SolverStudio's code is its own; only these choices are taken over.)

### 5.2 Elmer 26.1 (CSC, native Windows build): partitioned, Elmer's own solvers and coupling loop
FlowSolve (Navier-Stokes in ALE form, stabilised equal-order P2 elements, BDF2), ElasticSolve (finite elasticity,
Bossak with Elmer's default alpha -0.05; see 9.4 for why not alpha 0), MeshSolve (linear-elastic mesh motion, a fictional stiffness
higher near the flap: 100 within one flap thickness of it, 10 within three, 1 beyond - zones of the fluid mesh, each
its own body) iterated inside every time step by Elmer's coupled-system loop. How the flap is loaded and what is
relaxed (measured 2026-12-14, FSI1, mesh level 1):
| set-up | ux(A) | uy(A) | drag | lift | coupled iterations |
|---|---|---|---|---|---|
| FSI BC, flap displacement relaxed 0.5 | -7.7 % | -17.5 % | +0.04 % | -26.2 % | 18 |
| nodal loads, flap displacement relaxed 0.5 | -2.5 % | -28.2 % | +0.03 % | -16.7 % | 18 |
| FSI BC, nothing relaxed | -3.2 % | +1.3 % | +0.03 % | -0.3 % | 47 |
| nodal loads, nothing relaxed | +0.01 % | -0.10 % | +0.03 % | +0.35 % | 155 |
Relaxing the flap's displacement corrupts the mesh: ElasticSolve moves the mesh by its new (unrelaxed) solution, the
coupled loop then relaxes the stored solution, and the next call undoes the move with the relaxed values - the
difference stays in the mesh (Elmer source, fem/src/modules/ElasticSolve.F90: `CALL DisplaceMesh( Mesh, Displacement,
-1, ...)` at the start, `CALL DisplaceMesh( Mesh, Displacement, 1, ...)` in PostProcess; the relaxation is applied
afterwards by ComputeChange, fem/src/SolverBasics.F90, called from MainUtils.F90 once the solver has returned:
`x(1:n) = (1-Relaxation)*x0(1:n) + Relaxation*x(1:n)`; github.com/ElmerCSC/elmerfem, devel branch, read 2026-12-14). The fluid then sees about twice the flap's deflection (both relaxed rows fit the lift-vs-deflection
relation of the correct runs with the deflection doubled). So: steady runs load the flap with the consistent nodal
loads and relax nothing; over time (where an unrelaxed Dirichlet-Neumann loop diverges for a light flap) "FSI BC"
reads the flow, and the FLOW is relaxed between coupled iterations (FlowSolve's "Steady State Relaxation Factor",
0.5), which moves no mesh. A MATC expression for the mesh stiffness was tried first: evaluated at every assembly it
cost 1.5 s of every coupled iteration (11.7 s a time step); the zones give the same kind of field at 3.6 s a step. Elmer Models Manual
(https://www.nic.funet.fi/pub/sci/physics/elmer/doc/ElmerModelsManual.pdf, read 2026-12-14):
- ElasticSolve, chapter 7 "Finite Elasticity": rho0 u'' - Div S = b0, S = F Sigma(C), "In the basic case it is
  assumed that either Sigma(C) = lambda/2 [tr(C - I)] I + mu (C - I)" (7.2) = lambda tr(E) I + 2 mu E with
  E = 1/2 (C - I): St. Venant-Kirchhoff, as the benchmark; "By default the constitutive law (7.2) is employed."
  > "FSI BC  Logical  If this keyword has the value True, then the Navier-Stokes flow solution is used to determine the
  > surface force generated by the flow."
- FlowSolve, 2.2.3 "Arbitrary Lagrangian-Eulerian (ALE) coordinates":
  > "For problems involving deformations the transient Navier-Stokes equation must be solved using Arbitrary
  > Lagrangian-Eulerian (ALE) frame of reference. Assume that the mesh velocity during the nonlinear iteration is c.
  > Then the convective term yields ((u - c) . grad) u"
  > "Stabilize  Logical  If this flag is set true the solver will use stabilized finite element method when solving
  > the Navier-Stokes equations."
- MeshSolve, chapter 40: "For time dependent simulations the mesh deformation velocity is also computed. The name of
  this variable is Mesh Velocity." ; "Mesh Update i  Equals Displacement i  Including such lines with i=1,2,3 in the
  boundary condition setting will give the position of the updated mesh on the boundary directly in terms of the
  solution of the displacement solver." ; "Note that in this context the values of the material parameters are
  fictional, and may be chosen to help convergence or quality of the resulting mesh."
- SaveScalars, 60.5 "Force resulting from flow solution": "It is assumed that for the flow solver is set Calculate
  Loads = True ... Then the force acting on the boundary is obtained by summing up the nodal forces on the boundary."
ElmerSolver Manual (https://www.nic.funet.fi/pub/sci/physics/elmer/doc/ElmerSolverManual.pdf):
- > "Steady State Max Iterations  Integer  The maximum number of coupled system iterations. For steady state analysis
  > this means it literally, for transient analysis this is the maximum number of iterations within each time step."
- > "Many of the keywords used to control the Nonlinear System have a corresponding keyword for the Steady State."
  (Steady State Relaxation Factor; relaxed variable u'_i = lambda u_i + (1 - lambda) u_{i-1})
- > "The second order time derivatives are approximated by either using the Bossak method or reformulating the second
  > order equations as equivalent systems of first order equations." ; "Bossak Alpha  Real [-0.05]"
Elmer's own FSI tests use these keywords together (https://github.com/ElmerCSC/elmerfem, fem/tests/fsi_box/box.sif):
> `Fsi BC = Logical True` / `Mesh Update 1 = Equals Displacement 1` / `Velocity 1 = Equals Mesh Velocity 1`

**MeshSolve's second-order mesh velocity is two thirds of the true one** (found 2026-12-14, the cause of the FSI2
error in 9.4). Elmer source, https://github.com/ElmerCSC/elmerfem/blob/devel/fem/src/modules/MeshSolve.F90 (devel
branch, read 2026-12-14), "Compute Mesh Velocity Order" 2:
> `MeshVelocity(l-m) = ( &`
> `     MeshUpdate(j-m) - (4.0d0/3.0d0)*Solver % Variable % PrevValues(j-m,1) &`
> `     + (1.0d0/3.0d0)*Solver % Variable % PrevValues(j-m,2) ) / dt`
that is (x(n+1) - 4/3 x(n) + 1/3 x(n-1)) / dt, while the BDF2 derivative is (3 x(n+1) - 4 x(n) + x(n-1)) / (2 dt) =
3/2 of it (for x = c t the formula gives 2/3 c); order 3 likewise gives 6/11 of BDF3. Measured in the stopped FSI2
run: the fluid velocity at A (Velocity = Equals Mesh Velocity) over the BDF2 derivative of A's displacement, median
over t = 5 - 7.5 s: 0.6667 (x) and 0.6668 (y) - the flap pushed the fluid at 2/3 of its own speed, and FlowSolve's
ALE convection used the same 2/3 mesh velocity. Steady runs (no mesh velocity), the rigid flap (CFD3) and the flap
alone (CSM3) never see it, which is why each of them verified. The fix uses Elmer's own keyword "Timestep Scale"
(https://github.com/ElmerCSC/elmerfem/blob/devel/fem/src/MainUtils.F90:
`DTScal = ListGetConstReal( Params, 'Timestep Scale', Found )` ... `Solver % dt = DtScal * dt`; listed in Elmer's
SOLVER.KEYWORDS as `Solver:Real: 'Timestep Scale'`): MeshSolve gets 2/3 dt (dt appears in MeshSolve only in the
mesh-velocity formula), so the formula returns the BDF2 derivative - measured on a 0.3 s run: mesh velocity / BDF2
derivative 1.0000 in both directions.

### 5.3 Independence
Different programs (DOLFINx forms compiled by FFCx vs Elmer's Fortran solvers), different fluid discretisations
(inf-sup stable Taylor-Hood vs Elmer's stabilised equal-order elements), different coupling (one monolithic Newton
system vs a partitioned loop of three separate solvers), different time integration (theta scheme on the first-order
system vs Elmer's BDF2 for the fluid and Bossak / Newmark for the structure), different mesh motion (biharmonic over
time, harmonic with 1/J when steady, vs Elmer's linear-elastic mesh by zones), different force evaluation (residual
of the fluid momentum at the wetted dofs vs Elmer's nodal loads) and force transfer (none needed in one system vs
Elmer's FSI BC / nodal loads). They share only the geometry and the mesh generator (Gmsh); the mesh is an input, not
a solver.

## 6. Notes
- Outflow pressure level: the benchmark sets "the reference pressure at the outflow to have zero mean value". Both
  solvers use the traction-free outflow (sigma n = 0), which for the developed Poiseuille profile there gives p = 0.
  Estimate of why it matters for FSI1 ux(A): the Poiseuille pressure drop from the flap to the outflow is
  12 mu Ubar / H^2 x 1.9 m = 12 x 1 x 0.2 / 0.1681 x 1.9 = 27 Pa; a uniform 27 Pa on the plane-strain flap (bulk
  modulus lambda + mu = 2.5e6 Pa) shortens it by 27 / (2 x 2.5e6) x 0.351 m = 1.9e-6 m, 8 % of ux(A) = 2.27e-5 m.

## 7. Sources dropped
- The 2006 proposal itself is in a Springer book (LNCSE 53); no open copy at its authors' site: the TU Dortmund
  paper links https://wwwold.mathematik.tu-dortmund.de/lsiii/cms/papers/TurekHronRazzaqWobker2009.pdf and
  .../papers/TurekHronMadlikRazzaqWobkerAcker2010.pdf answered "404 Not Found"; a copy on typeset.io (a third-party
  aggregator) was not used.
- Wick's paper (Archive of Numerical Software 1 (2013), journals.ub.uni-heidelberg.de) answered with an anti-bot
  challenge page ("Making sure you're not a bot!") and its core.ac.uk copy with "Enable JavaScript and cookies to
  continue": both refuse automated reading, so only his open code repository (GitHub) is quoted.
- The JOSS landing page holds metadata only; the paper's PDF (theoj.org, CC BY 4.0) was read instead.

## 8. FEniCSx solver: what the mesh motion and the linear algebra needed (measured 2026-12-14, mesh level 1)

**Mesh motion.** FSI2 swings the flap's tip by +-8 cm. The fluid mesh follows it by an extension of the flap's
displacement; its health is watched as the smallest det F of the fluid cells (at their corners and centre):
| extension | result |
|---|---|
| harmonic, stiffened by 1/J (Wick's step-fsi.cc) | a cell folds at t = 8.12 s (min det F -0.004 at (0.599, 0.214), the fluid cell at the flap tip's upper corner); the matrices then go bad: the run stalled at t = 8.59 s with 2.7 GB |
| harmonic, stiffened by the reference cell size (largest / own area)^1 | folds at t = 8.56 s (-0.299, same corner) |
| harmonic, 1/J^3 | Newton diverged (restart from the t = 8 s state) |
| neo-Hookean pseudo-solid (mu = lambda, energy unbounded as J -> 0) | min det F -0.056 at (0.602, 0.207) at t = 8.40 s (the tip face's upper corner) |
| biharmonic (mixed: eta = -Laplace u, du/dn = 0 on every fluid boundary) | see below |
Why: the flap's tip corners are re-entrant 270 degree corners of the fluid, where any second-order extension
(Laplace, elasticity) has a singular gradient (r^-1/3 for Laplace); stiffening changes its size, not its order. The
fourth-order (biharmonic) extension has a bounded gradient there - the reason turtleFSI calls the Laplace lifting
"most suitable for small deformations" and the bi-harmonic one able to "handle larger mesh deformations" (JOSS paper,
section 5.1). FSI1 (tip deflection 0.8 mm) is unaffected: harmonic and biharmonic give the same outputs to 0.35 %
(uy 8.2636e-4 vs 8.2351e-4; drag 14.28923 vs 14.28924).

**Linear algebra** (SciPy's SuperLU; the pack has no PETSc). Fill and time of one factorisation:
| matrix | setting | time | factor entries |
|---|---|---|---|
| FSI2, t = 0 (31,254 unknowns) | symmetric mode (MMD on A + A^T, diagonal pivots, threshold 1e-3) | 14 s | 29 M |
| same | + structure's kinematic rows scaled by 2 theta (lambda + 2 mu) / their diagonal | 0.4 s | 5.8 M |
| FSI2, t = 8.55 s | the same scaled setting | 0.6 s | 9.1 M - but threshold 1e-2: 60 s, 65 M |
| same | COLAMD, partial pivoting | 1.4 s | 20.6 M |
| FSI1 steady, biharmonic (45,942 unknowns), later Newton step | COLAMD partial pivoting / symmetric mode | 11.8 s / 30.6 s | 47.6 M / 47.2 M |
| same, Jacobian without the fluid's shape derivatives | COLAMD partial pivoting | 1.2 s | 11.7 M |
The symmetric-mode trick (from the vibro-acoustics solver) is fragile here; COLAMD with partial pivoting is the
default now. Held dofs get their columns zeroed as well (an identity row under a full column invited off-diagonal
pivots: diagonal / column maximum 6e-7). In a steady run the structure's v- and u-rows are swapped (both had zero
diagonals: 17 s -> 1.3 s a factorisation).

## 9. Results (each solver against the published values; tolerances of section 4)

### 9.1 FEniCSx
| case | mesh (level: triangles, unknowns) | dt | output: value (vs reference) | wall |
|---|---|---|---|---|
| CSM1 | 1: 3,588 (flap 438), 31,254 | steady | ux -7.1608e-3 (-0.37 %), uy -6.5962e-2 (-0.21 %) | 4 s |
| CFD1 | 1 | steady | drag 14.2881 (-0.03 %), lift 1.12343 (+0.39 %) | 7 s |
| FSI1 | 1 (harmonic mesh motion) | steady | ux 2.2617e-5 (-0.39 %), uy 8.2636e-4 (+0.67 %), drag 14.28923 (-0.04 %), lift 0.76759 (+0.50 %) | 11 s |
| FSI2 | 1: 45,942 unknowns (biharmonic) | 0.01 s, 15 s | uy amplitude 8.3265e-2 (+2.04 %), frequency 1.9231 Hz (-0.36 %), ux mean -1.5487e-2 (+4.29 %), ux amplitude 1.3425e-2 (+5.71 %), drag mean 218.08 (+1.40 %), drag amplitude 76.83 (-1.06 %), lift amplitude 233.36 (-1.87 %); not scored: uy mean 1.295e-3 (published 1.30e-3), lift mean 1.40 (0.61), drag frequency 3.853 Hz (3.86) | 36 min |
| FSI2 | 1 | 0.02 s | Newton diverged at t = 9.4 s, as the oscillation neared its full amplitude (the flap's tip moves ~2 cm a step): the time-shifted Crank-Nicolson scheme needs dt <= 0.01 for FSI2, as Wick's step-fsi.cc states for its own (section 5.1) | 11 min |
| CSM1 | 2: 7,981 (flap 980) | steady | ux -7.17394e-3 (-0.19 %), uy -6.60304e-2 (-0.11 %) | (bench) |
| CFD1 | 2 | steady | drag 14.2907 (-0.02 %), lift 1.12182 (+0.25 %) | (bench) |
| FSI1 | 2 (harmonic) | steady | ux 2.26461e-5 (-0.26 %), uy 8.26036e-4 (+0.63 %), drag 14.2918 (-0.02 %), lift 0.765696 (+0.26 %) | (bench) |
| CSM3 | 1 | 0.005 s, 10 s | uy mean -6.3669e-2 (+0.10 %), uy amplitude 6.4174e-2 (-1.51 %), ux mean -1.4077e-2 (-1.60 %), ux amplitude 1.4075e-2 (-1.61 %), frequency 1.0952 Hz (-0.39 %) - theta = 1/2 + dt damps the free swing a little | ~2 min |
| CFD3 | 1 | 0.005 s, 8 s | drag mean 439.82 (+0.08 %), drag amplitude 6.710 (+19.4 %), lift amplitude 451.9 (+3.2 %), frequency 4.3951 Hz (-0.01 %) | 5 min |
| CSM3 | 1 | 0.0025 s, 10 s | uy mean -6.4271e-2 (+1.04 %), uy amplitude 6.4708e-2 (-0.69 %), ux mean / amplitude -1.4446e-2 / 1.4446e-2 (+0.99 %), frequency 1.0954 Hz (-0.37 %) | ~4 min |
| CFD3 | 1 | 0.01 s, 8 s | drag mean 439.71 (+0.06 %), drag amplitude 6.380 (+13.6 %), lift amplitude 442.88 (+1.16 %), frequency 4.3742 Hz (-0.49 %) | ~3 min |
| FSI1 | 3: 13,834 triangles (flap 1,522), 119,092 unknowns | steady | not run to the end: the first factorisation passed 2.4 GB (the per-run limit on this shared PC is ~2 GB) and the run was stopped | - |

### 9.2 Elmer
| case | mesh | dt | output: value (vs reference) | wall |
|---|---|---|---|---|
| CSM1 | 1 (the flap's 438 triangles) | steady | ux -7.16080e-3 (-0.37 %), uy -6.59618e-2 (-0.21 %) - FEniCSx's numbers to 6 digits (same mesh, same element, same law) | 1 s |
| CFD1 | 1 (the fluid's 3,150 triangles) | steady | drag 14.29705 (+0.03 %), lift 1.12225 (+0.29 %) | 5 s |
| FSI1 | 1 (nodal loads, nothing relaxed) | steady | ux 2.27079e-5 (+0.01 %), uy 8.20030e-4 (-0.10 %), drag 14.29815 (+0.03 %), lift 0.76644 (+0.35 %); 155 coupled iterations | 90 s |
| CSM1 | 2 | steady | the same as FEniCSx to 6 digits (-0.19 %, -0.11 %) | (bench) |
| CFD1 | 2 | steady | drag 14.2957 (+0.02 %), lift 1.1245 (+0.49 %) | (bench) |
| FSI1 | 2 | steady | ux 2.26867e-5 (-0.08 %), uy 8.28050e-4 (+0.87 %), drag 14.2968 (+0.02 %), lift 0.765571 (+0.24 %) | (bench, both solvers 303 s) |
| CSM3 | 1, Bossak alpha 0 | 0.005 s, 10 s | uy mean -6.35085e-2 (-0.15 %), uy amplitude 6.50352e-2 (-0.19 %), ux mean / amplitude -1.42633e-2 / 1.42633e-2 (-0.29 %), frequency 1.0951 Hz (-0.40 %) | ~2 min |
| CSM3 | 1, Bossak alpha -0.05 (the setting now) | 0.005 s, 10 s | uy mean -6.34166e-2 (-0.30 %), uy amplitude 6.49459e-2 (-0.33 %), ux mean / amplitude -1.41875e-2 / 1.41870e-2 (-0.82 %), frequency 1.0950 Hz (-0.41 %) - alpha damps the flap's higher bending modes, which the last-period max / min picks up | 3 min |
| CFD3 | 1 | 0.005 s, 8 s | drag mean 440.92 (+0.34 %), drag amplitude 6.511 (+15.9 %), lift amplitude 429.45 (-1.91 %), frequency 4.4030 Hz (+0.17 %) | 17 min |
| FSI1 | 3: 13,834 triangles | steady | ux 2.27316e-5 (+0.12 %), uy 8.09290e-4 (-1.41 %), drag 14.2960 (+0.01 %), lift 0.764553 (+0.11 %); 153 coupled iterations, 308 MB | 9 min |
| CFD3 | 1 | 0.01 s, 8 s | drag mean 441.26 (+0.41 %), drag amplitude 6.471 (+15.2 %), lift amplitude 433.91 (-0.89 %), frequency 4.3471 Hz (-1.10 %) | 16 min |
| CSM3 | 1, Bossak alpha -0.05 | 0.0025 s, 10 s | uy mean -6.4242e-2 (+1.00 %), uy amplitude 6.4886e-2 (-0.42 %), ux mean / amplitude -1.4495e-2 / 1.4495e-2 (+1.33 %), frequency 1.0954 Hz (-0.37 %) | ~3 min |
| FSI2, first run | 1 (FSI BC, flow relaxed 0.5, coupled tolerance 1e-5) | 0.01 s | mesh velocity 2/3 of the true one (9.4): on the record to t = 7.67 s uy amplitude 0.1173 (+43.8 %), frequency 2.078 Hz (+7.7 %), drag mean 317 (+47 %), lift amplitude 601 (+153 %); stopped | 31 min to 7.6 s |
| FSI2, second run | 1, mesh velocity fixed, Bossak alpha 0 | 0.01 s | to t = 12 s within every tolerance (uy amplitude -1.66 %, frequency -0.10 %, drag mean -1.86 %, lift amplitude -3.98 %); a step-to-step zigzag then grew and the coupled loop diverged at t = 13.28 s (9.4) | 70 min to 13.3 s |
| FSI2 | 1, mesh velocity fixed, Bossak alpha -0.05 | 0.01 s, 15 s | uy amplitude 8.0330e-2 (-1.56 %), frequency 1.9276 Hz (-0.12 %), ux mean -1.4837e-2 (-0.09 %), ux amplitude 1.2546e-2 (-1.21 %), drag mean 208.31 (-3.14 %), drag amplitude 69.20 (-10.89 %), lift amplitude 229.05 (-3.68 %); not scored: uy mean 1.305e-3 (published 1.30e-3), lift mean 1.25 (0.61), drag frequency 3.862 Hz (3.86); 8,572 coupled iterations (5.7 a step, at most 12), mesh velocity / flap velocity 1.0000 | 65 min |

### 9.3 The two solvers against each other
**FSI2 (level 1, dt 0.01; FEniCSx's run and Elmer's final run, the same mesh and step), each output's difference
over its tolerance: uy amplitude 0.72, frequency 0.08, ux mean 0.44, ux amplitude 0.69, drag mean 0.91, drag
amplitude 0.66, lift amplitude 0.18 - they agree on every scored output and each matches every published value:
VERIFIED** (flutter.compare: "FEniCSx and Elmer agree on every scored output; FEniCSx, Elmer also match the published
FSI2 values"). FSI1 level 2: largest difference / tolerance 0.08 (VERIFIED); CSM1 identical; CFD1 0.05; CSM3 at
dt 0.005 0.40 (Elmer alpha -0.05; 0.44 with alpha 0) and at dt 0.0025 0.09; CFD3 at dt 0.005 0.51 and at dt 0.01 0.21
(all VERIFIED). FSI1 at level 1:
ux 2.2617e-5 / 2.2708e-5 (0.40 % apart), uy 8.2636e-4 / 8.2003e-4 (0.77 %), drag 14.2892 / 14.2982 (0.06 %), lift
0.76759 / 0.76644 (0.15 %): within the tolerances of section 4 - VERIFIED.

### 9.3a Mesh and time-step studies (deviation from the published value, %)
| case, output | FEniCSx | Elmer |
|---|---|---|
| FSI1 uy, levels 1 / 2 / 3 | +0.67 / +0.63 / (level 3 over the memory limit) | -0.10 / +0.87 / -1.41 |
| FSI1 drag, levels 1 / 2 / 3 | -0.04 / -0.02 / - | +0.03 / +0.02 / +0.01 |
| FSI1 lift, levels 1 / 2 / 3 | +0.50 / +0.26 / - | +0.35 / +0.24 / +0.11 |
| CSM1 uy, levels 1 / 2 | -0.21 / -0.11 | -0.21 / -0.11 |
| CFD1 drag / lift, levels 1 / 2 | -0.03 / +0.39, -0.02 / +0.25 | +0.03 / +0.29, +0.02 / +0.49 |
| CSM3 uy amplitude / frequency, dt 0.005 / 0.0025 | -1.51 / -0.39, -0.69 / -0.37 | -0.33 / -0.41, -0.42 / -0.37 |
| CFD3 lift amplitude / frequency, dt 0.01 / 0.005 | +1.16 / -0.49, +3.2 / -0.01 | -0.89 / -1.10, -1.91 / +0.17 |
| FSI2, dt 0.02 / 0.01 | Newton diverged at t = 9.4 s / every output within tolerance | - / every output within tolerance |
Elmer's FSI1 uy scatters by +-1.4 % between levels while its drag and lift converge (+0.03 -> +0.01 %, +0.35 ->
+0.11 %); uy (0.82 mm) is the bending of the flap under a lift that is mostly the small difference of the pressures
on its two faces. The cause of the scatter was not isolated; all three levels are inside the 3 % tolerance. The
published FSI2 table itself changes by 3 % in uy amplitude from its level 2 (992 elements) to level 4 (7.93e-2 ->
8.17e-2 at dt 0.01), the size of the differences seen here.

### 9.4 Elmer and FSI2: the error found and fixed
First run (2026-12-14 afternoon, before the fix): each half of Elmer's model was right on its own over time - the
flap swinging under gravity (CSM3, within 0.4 % of every published value) and the flow around the rigid flap shedding
vortices (CFD3, lift amplitude -1.9 %, frequency +0.17 %) - and the steady coupled case was right (FSI1, within 0.9 %
at level 2). Coupled over time it was not: from the same start (uy +-2.7e-4 / +-3.0e-4 m at t = 2 - 2.5 s) the
flap's oscillation grew at 1.6 per second against FEniCSx's 1.0 per second and settled near +-0.117 m (evaluated
on the record to t = 7.67 s: uy amplitude +43.8 %, frequency 2.078 Hz +7.7 %, drag mean +47 %, lift amplitude
+153 %). Partitioned-coupling inconsistencies (wall velocity vs the flap's Newmark velocity, FSI BC traction) were the
first suspects; the cause was simpler: MeshSolve's order-2 mesh velocity is 2/3 of the true one (section 5.2, the
formula quoted) - the flap pushed the fluid at 2/3 of its own speed (measured ratio 0.6667), and the fluid's ALE
convection used the same 2/3. Steady runs have no mesh velocity, CFD3 no moving mesh and CSM3 no fluid, which is why
all of them verified. With MeshSolve given 2/3 dt ("Timestep Scale", the ratio measured 1.0000) the growth follows
FEniCSx's: half-range of uy over t = 3 - 3.5 / 3.5 - 4 / 4 - 4.5 / 4.5 - 5 s 4.80e-4 / 8.07e-4 / 1.367e-3 /
2.258e-3 m against FEniCSx's 4.89e-4 / 8.22e-4 / 1.394e-3 / 2.290e-3 (the first run: 9.6e-4 / 2.1e-3 / 4.9e-3 /
1.1e-2).
flutter_elmer.py checks the ratio on every run over time (after 30 steps and at the end; more than 2 % off stops the
run with a message): a later Elmer whose MeshSolve returns the true velocity would otherwise be scaled to 1.5.

Second run (with the fix, Bossak alpha 0 as before): the flap settled at the published amplitude - the record up to
t = 12 s evaluated over its last full period: uy amplitude 8.0248e-2 (-1.66 %), frequency 1.9281 Hz (-0.10 %), ux mean
-1.4765e-2 (-0.57 %), ux amplitude 1.2576e-2 (-0.98 %), drag mean 211.06 (-1.86 %), drag amplitude 73.71 (-5.07 %),
lift amplitude 228.33 (-3.98 %): every one within its tolerance, and within FEniCSx's by 0.09 - 0.74 of the
tolerance. But at t = 13.11 s the wall velocity at A jumped in one step (0.74 -> 1.62 m/s), began to alternate from
step to step and the coupled loop diverged at t = 13.28 s (ElementMetric: degenerate elements - of the flap, once
its displacement had run away). The step-to-step zigzag of the wall velocity at A (4th difference / 16, largest per
second) had grown with the flutter (8e-7 m/s at t = 1 s, 9e-5 at 4 s, 1.1e-3 at 7 s), held near 5e-4 from t = 8 to
10 s, then grew again (3.0e-3 at 11 s, 4.1e-2 at 12 s) until it broke loose. Newmark's average-acceleration rule
(Bossak alpha 0) does not damp step-to-step oscillations at all (spectral radius 1 at every omega dt). Elmer's default alpha -0.05
damps them (spectral radius of the scheme 0.95 at omega dt = pi, 0.91 as omega dt -> infinity) while the flutter mode
(omega dt = 0.12) gets a damping ratio of 1.2e-5 and CSM3's swing (omega dt = 0.035) 2.8e-7 (amplification matrix of
the Bossak scheme, gamma = 1/2 - alpha, beta = (1 - alpha)^2 / 4, computed 2026-12-14) - so the runs over time now
use -0.05.

Third run (fix + alpha -0.05): the zigzag (4th difference / 16 of the wall velocity at A, largest per second) was
half the second run's while the flutter grew (t = 5 - 7 s: 7.3e-5 / 2.1e-4 / 6.1e-4 against 1.4e-4 / 6.6e-4 /
1.1e-3 m/s), about the same once it had settled (5e-4 at t = 8 - 11 s), and stayed there where the second run's grew
(t = 11 - 15 s: 5.1e-4 / 5.0e-4 / 5.0e-4 / 5.3e-4 against 3.0e-3 / 4.1e-2 / blow-up); the flutter itself was unchanged
(uy half-range over t = 6 - 7 s 1.460e-2 in both runs). The run reached t = 15 s: every scored output within its tolerance
(9.2), within FEniCSx's by 0.08 - 0.91 of the tolerance (9.3).
