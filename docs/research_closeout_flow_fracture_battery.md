# Research close-out: compressible flat plates, Turek-Hron FSI, curved crack fronts, BattMo, TMR SST

Date: 2026-12-10. Written for plan items B1, B2, B7, B14 and B15 (`docs/plan_closeout_2026-12-10.md`).

How this was done:
* Only public web pages, public data files, public-domain NASA/NACA reports, arXiv, author-hosted notes and public
  GitHub source were used. No archives, caches or user-agent tricks. No licensed standards or paywalled papers were
  downloaded. Every downloaded PDF was checked for a licensee/watermark line: none had one.
* Every number below has its value, a verbatim quote (or the verbatim data-file line), the URL and the conditions.
  If I derived a number myself it is marked **(my calc)** and the formula is shown. Scripts used for my calcs:
  van Driest II, Eckert reference temperature, compressible similarity ODE (scipy `solve_bvp`), elliptic integral
  (scipy `ellipe` plus quadrature check), FSI statistics from the reference time series.
* Some sites failed and were dropped, not worked around (see the last section).
* Many formulas on the TMR and FEATFLOW pages exist only as LaTeX alt-texts of equation images. I transcribed them with
  the LaTeX markup simplified (`\left`, `\right`, `{\rm ...}` and `\frac` written out). Numbers and symbols are unchanged.
  Data-file lines and source-code lines are copied exactly, in backticks.

---------------------------------------------------------------------------------------------------------------------

## 1. Turbulent compressible flat plate (B1): NASA TMR 2DZP and 2DZPH, van Driest II

### 1.0 Where the TMR lives now

The old host `turbmodels.larc.nasa.gov` now gives a TLS certificate mismatch. The TMR says it has moved:

> "As of 02/24/2026, the entire TMR site has been relocated to GitHub; the original NASA Langley URL now redirects to a
> page that points to this new site. ... New site: https://tmbwg.github.io/turbmodels/index.html"

URL: https://tmbwg.github.io/turbmodels/index.html. All TMR links below point to `tmbwg.github.io/turbmodels/`.

### 1.1 2DZP verification case (M = 0.2): conditions

URL: https://tmbwg.github.io/turbmodels/flatplate.html

| Item | Value | Verbatim quote |
|---|---|---|
| Mach number | 0.2 | "The turbulent flat plate case was run at M = 0.2, at a Reynolds number of Re = 5 million based on length "1" of the grid. The body reference length is 2 units." |
| Reynolds number | 5e6 per unit length; Re_x = 5e6 at x = 1, 1e7 at x = 2 | "this means that the Re_x at x=1 was 5 million, and Re_x at x=2 (the downstream end of the plate) was 10 million." |
| Domain height | y = L (BL thickness about 0.03 L) | "the maximum boundary layer thickness is about 0.03 L, so the grid height of y=L is far enough away to have very little influence." |
| Compressibility | compressible code case | "although M=0.2 is low enough that the flow is "essentially" incompressible, this is a compressible flow verification case." |
| Freestream T | 540 deg R (300 K) | CFL3D input line `0.2000    00.000       0.0     5.000     540.0` under `XMACH ALPHA BETA REUE,MIL TINF,DR` (https://tmbwg.github.io/turbmodels/FlatPlate/SST/cfl3d_typical.inp). SU2's copy of the case: "Freestream Temperature = 300 K" (https://su2code.github.io/vandv/Flat_Plate/) |
| Wall | adiabatic no-slip | SU2 V&V page: "The length of the flat plate is 2 meters, and it is represented by an adiabatic no-slip wall boundary condition." (CFL3D input uses BC `2004` with `TWTYPE 0.`) |
| Gas model | perfect gas, Pr 0.72, Pr_t 0.90, Sutherland | https://tmbwg.github.io/turbmodels/sst.html: "with perfect gas assumed and Pr = 0.72, Pr_t = 0.90, and Sutherland's law for dynamic viscosity." Sutherland constants (https://tmbwg.github.io/turbmodels/implementrans.html): "mu_0 = 1.716 x 10^-5 kg/(ms)", "T_0 = 491.6 R", "S = 198.6 R" |

### 1.2 Grids, cell counts, y+

URL: https://tmbwg.github.io/turbmodels/flatplate_grids.html

> "A series of 5 nested 2-D grids are provided. Each coarser grid is exactly every-other-point of the next finer
> grid, ranging from the finest 545 x 385 to the coarsest 35 x 25 grid. The finest grid has minimum spacing at the
> wall of y=5 x 10^-7, giving an approximate average y+=0.1 over the plate at the Reynolds number run. Even the
> coarsest grid has reasonably fine wall-normal spacing, giving an approximate average y+=1.7 over the plate."

> "flatplate_clust2.p2dfmt.gz: (2-D) 545 x 385 (449 points on solid plate)" ... "flatplate_clust2_4levelsdown_35x25.p2dfmt:
> (2-D) 35 x 25 (29 points on solid plate)"

Cell counts (SU2 V&V page, https://su2code.github.io/vandv/Flat_Plate/):
> "35x25 - 816 quadrilaterals / 69x49 - 3264 quadrilaterals / 137x97 - 13056 quadrilaterals / 273x193 - 52224
> quadrilaterals / 545x385 - 208896 quadrilaterals"

All grids (PLOT3D, CGNS, AFLR3, structured/quad/tri) are in one zip:
https://www.nasa.gov/wp-content/uploads/2026/02/flatplategrids-grids.zip (linked from the grids page).

y+ sensitivity of omega models (URL: https://tmbwg.github.io/turbmodels/flatplate_val_ypluseffect.html):
> "Conventional wisdom states that grids for turbulent flow RANS (when integrating to the wall, i.e., without wall
> functions) should be constructed so that the average minimum y+ is less than 1."

> "For example, with the omega-based models, use of a grid with average minimum y+ of 0.8 produced a drag coefficient
> between 2-3% low compared to use of a grid with average minimum y+ of 0.1. This increased dependency should be
> recognized when using omega-based models."

(Conditions: 225 x 97 grids, M = 0.2, Re = 5e6 per unit length; minimum spacing 0.5e-6 to 32e-6.)

**(my calc)** first-cell y+ of the finest grid: y+ = dy * Re_unit * sqrt(cf/2) for M = 0.2 (Tw = T_inf):
5e-7 * 5e6 * sqrt(0.00269085/2) = **0.092** at x = 0.97, consistent with the quoted "average y+=0.1".

### 1.3 Published SST-Vm skin friction, CFL3D and FUN3D (2DZP)

URL: https://tmbwg.github.io/turbmodels/flatplate_sst.html

> "Two independent compressible RANS codes, CFL3D and FUN3D, were used to compute this zero-pressure-gradient flat
> plate flow with the Menter shear stress transport model (version SST-Vm - see full description on Menter Shear
> Stress Transport page). The full series of 5 grids were used."

> "Note that although particular SST-Vm results are described in detail here, results using the SST-V and SST model
> version are nearly identical for this flat plate case."

Freestream turbulence used by both codes:
> "k_farfield = 9 x 10^-9 a_inf^2 (here = 1.125 U_inf^2/Re_L)" ; "omega_farfield = 1 x 10^-6 rho_inf a_inf^2/mu_inf
> (here = 125 U_inf/L)" ; "a reasonable level of freestream turbulent eddy viscosity of mu_t/mu_inf = 0.009";
> "For this case these correspond to freestream turbulence intensity=0.039% and freestream turbulent viscosity
> (relative to laminar)=0.009."

Grid convergence of cf at x = 0.970084071 (Re_x = 4.850e6) - data file
https://tmbwg.github.io/turbmodels/FlatPlate/SST/cf_convergence_sstv.dat (columns N, h^2, h, C_f):

| Grid (N cells) | CFL3D cf (verbatim line) | FUN3D cf (verbatim line) |
|---|---|---|
| 545x385 (208896) | `208896.  4.78707e-6  2.18794e-3  0.269085355E-02` | `208896.  4.78707e-6  2.18794e-3  0.269054633489452E-02` |
| 273x193 (52224) | `52224.  1.91483e-5  4.37588e-3  0.268299226E-02` | `52224.  1.91483e-5  4.37588e-3  0.268166367933517E-02` |
| 137x97 (13056) | `13056.  7.65931e-5  8.75175e-3  0.266477116E-02` | `13056.  7.65931e-5  8.75175e-3  0.265845195545244E-02` |
| 69x49 (3264) | `3264.  3.06373e-4  1.75035e-2  0.262624887E-02` | `3264.  3.06373e-4  1.75035e-2  0.260951403464322E-02` |
| 35x25 (816) | `816.  1.22549e-3  3.50070e-2  0.255183387E-02` | `816.  1.22549e-3  3.50070e-2  0.251561562813413E-02` |

GCI of cf at x = 0.97 (finest 3 grids, same page):
> "CFL3D | 1.21 | 0.292% | 0.221% | 0.277%" and "FUN3D | 1.39 | 0.330% | 0.204% | 0.256%"
> (columns: apparent order p, e_a^21, e_ext^21, GCI_fine^21)

**(my calc)** grid-extrapolated cf(x=0.97) = cf_fine / (1 - e_ext): CFL3D 0.00269085/(1-0.00221) = **0.0026968**;
FUN3D 0.00269055/(1-0.00204) = **0.0026960**.

cf along the plate, finest 545 x 385 grid - data file https://tmbwg.github.io/turbmodels/FlatPlate/SST/cf_plate_sstv.dat
(columns x, cf; Re_x = 5e6 * x):

| x | Re_x | CFL3D (verbatim line) | FUN3D (verbatim line) |
|---|---|---|---|
| 0.5015102 | 2.508e6 | ` 5.015102029E-01 2.964085201E-03` | ` 5.015102029E-01 2.962191822E-03` |
| 0.9700841 | 4.850e6 | ` 9.700840712E-01 2.690853551E-03` | ` 9.700840712E-01 2.690546447E-03` |
| 1.0012156 | 5.006e6 | ` 1.001215577E+00 2.678780351E-03` | ` 1.001215577E+00 2.678498626E-03` |
| 1.9033434 | 9.517e6 | ` 1.903343439E+00 2.451895038E-03` | ` 1.903343439E+00 2.449943218E-03` |

Plate drag coefficient (reference area 2, one side) - https://tmbwg.github.io/turbmodels/FlatPlate/SST/drag_convergence_sstv.dat:
CFL3D finest `208896.  4.78707e-6  2.18794e-3  0.285332397E-02`; FUN3D finest `208896.  4.78707e-6  2.18794e-3  0.2844174E-02`.
Page note: "prior to April 2, 2010, the drag coefficient numbers posted on this page were scaled too high by a factor
of 2, because an incorrect reference area (of 1 instead of 2) was used." (The freestream-turbulence table on the page
lists "0.284557" for C_d on 273x193; the data file gives `0.284557154E-02`, so that table omits the 1e-2 factor -
my reading.) Drag GCI on the same page: "CFL3D | 1.34 | 0.272% | 0.177% | 0.222%" and "FUN3D | 1.07 | 0.804% | 0.726% |
0.914%". **(my calc)** extrapolated C_D = C_D,fine/(1 - e_ext): CFL3D 0.00285332/(1-0.00177) = 0.0028584,
FUN3D 0.00284417/(1-0.00726) = 0.0028650.

Sensitivity to freestream turbulence (273 x 193, CFL3D, same page): "The bottom line is that, within a "reasonable
range," the freestream turbulence levels made very little difference in the solution for this case (less than 0.1%
for all cases tested)."

OpenFOAM warning (https://tmbwg.github.io/turbmodels/openfoam_issues.html):
> "As of 2014, the implementation of SA, SST, and Wilcox2006 in the standard version of OpenFOAM did not match the
> equations given on this website. In paper AIAA-2014-2087 ... Gomez et al showed that, with coding modifications,
> OpenFOAM could match well with the results shown on this website for the 2D flat plate and 2D bump cases."
> "We do not keep track of code updates, so the issues described above may or may not still exist."

### 1.4 2DZPH high-Mach flat plate validation case (Mach 2 and Mach 5)

URL: https://tmbwg.github.io/turbmodels/ZPGflatplateSS_val.html

| Item | Value | Verbatim quote |
|---|---|---|
| Reynolds number | 15e6 per unit length | "running at a Reynolds number per unit length of Re = 15 million is sufficient to achieve desired Re_theta levels, and to allow the turbulence models to fully activate far enough upstream." |
| Grids | same 5 grids as 2DZP; results on 545 x 385 | "GRIDS (same as those used for Flat Plate Verification case)"; SST page: "The codes all used the same 545 x 385 grids, and gave fairly close results." |
| Mach 2 case | M 2, Tw/T_inf 1.712 (isothermal wall at about T_aw) | "M_freestream=2, T_w/T_freestream=1.712 (T_w/T_aw approx =1.0)" |
| Mach 5 cases | Tw/T_inf 1.090, 2.725, 5.450 | "M_freestream=5, T_w/T_freestream=1.090 (T_w/T_aw approx =0.2)" etc. |
| Comparison quantities | cf vs Re_theta (4000-13000); u+ vs y+ at Re_theta 10,000 | "Wall skin friction coefficient vs. Re_theta (for 4000 < Re_theta < 13,000)"; "u+ vs. y+ (at Re_theta=10,000)" |
| Definitions | cf on freestream q; theta with rho/rho_inf | "c_f = tau_w / (1/2 rho_inf U_inf^2)"; "theta = int_0^inf (rho/rho_inf)(u/U_inf)(1 - u/U_inf) dy"; "Re_theta = rho_inf U_inf theta / mu_inf" (equation image alt-texts) |
| Freestream T | 300 K | "Results from the van Driest transformations are plotted in the following figures, using freestream temperature of 300K and standard air conditions" (the typical CFL3D input for M = 5 has `TINF,DR 540.600`) |
| Transition caveat | | "at high Mach numbers (e.g., M > 2), CFD transition to fully turbulent wall-bounded flow can be delayed compared with flow at lower M." "results are only plotted for regions of the flow that were fully turbulent." |

SST-Vm results page (https://tmbwg.github.io/turbmodels/ZPGflatplateSS_val_sstv.html):
> "Both CFL3D and FUN3D used freestream turbulence intensity=0.004% (M=2) and 0.002% (M=5) and freestream turbulent
> viscosity (relative to laminar)=0.009"
> "Note that thorough grid studies were not performed for validation cases such as this one. ... these validation
> results shown should be considered representative, but not "truth.""
> "Note that these are compressible code results using the standard SST-V or SST-Vm model (no compressibility corrections)."

CFL3D SST-Vm cf vs Re_theta at M = 2 - data file https://tmbwg.github.io/turbmodels/ZPGflatplateSS_validation/highmach_cfl3d_cf_sstv.dat
(header: "SST-V model with (-2/3 rho k del_ij) term in production ignored", zone `ZONE, T="M=2, Tw/Tinf=1.712"`).
Verbatim lines bracketing Re_theta = 10,000: ` 9.970264648E+03 1.915489091E-03` and ` 1.003888086E+04 1.913309679E-03`.

### 1.5 van Driest II formula (source: TMR 2DZPH page, which cites White, Viscous Fluid Flow, 1974, pp. 632 ff)

URL: https://tmbwg.github.io/turbmodels/ZPGflatplateSS_val.html (formulas from the equation-image alt-texts, markup simplified):

* Incompressible Karman-Schoenherr: "c_{f,incomp}(Re_{\theta}) = ( 17.08 (log_10 Re_theta)^2 + 25.11 (log_10 Re_theta) + 6.012 )^{-1}"
* "T_{aw}=T_{\infty}(1+r\frac{\gamma-1}{2}M^2)" with "r=0.89 is the recovery factor"
* "C_f = \frac{1}{F_c} {c_{f,incomp}} (Re_{\theta}^{'})" ; "Re_theta' = Re_theta F_Re_theta" ; "F_{Re\theta}=\frac{\mu_\infty}{\mu_w}"
* Sutherland: "F_{Re\theta}=(T_inf/T_w)^{3/2} (T_w+110.4)/(T_inf+110.4)" "where temperatures are in degrees K"
* "F_c=\frac{T_{aw}/T_\infty-1}{(sin^{-1}A+sin^{-1}B)^2}" ; "A=\frac{2a^{2}-b}{(b^{2}+4a^{2})^{1/2}}" ; "B=\frac{b}{(b^{2}+4a^{2})^{1/2}}"
* "a=[(T_aw/T_inf - 1) T_inf/T_w]^{1/2}" ; "b=\frac{T_{aw}}{T_w}-1"
* Caveat: "the van Driest II transformation may yield too-high skin friction for strongly-cooled walls"; "Note that
  the theoretical correlations are imperfect."

**Worked number, adiabatic Mach 2 plate (my calc, reproduces the TMR data file to all digits):**
M = 2, gamma = 1.4, r = 0.89, T_inf = 300 K, adiabatic so T_w = T_aw.
T_aw/T_inf = 1 + 0.89*0.2*4 = 1.712 (T_w = 513.6 K); a = (0.712/1.712)^0.5 = 0.644894; b = 0; A = 0.644894; B = 0;
F_c = 0.712/(asin 0.644894)^2 = 0.712/0.700884^2 = **1.449398**;
F_Re_theta = (1/1.712)^1.5 * (513.6+110.4)/(300+110.4) = **0.678768**.
At Re_theta = 10,000: Re_theta' = 6787.7; c_f,inc = 1/(17.08*3.83172^2 + 25.11*3.83172 + 6.012) = 2.832888e-3;
**c_f = 2.832888e-3/1.449398 = 1.954528e-3.**

Check against the TMR file https://tmbwg.github.io/turbmodels/ZPGflatplateSS_validation/cf_vandriestII.dat, zone
`ZONE T="M=2.0, Tw/Tini=1.712, Tw/Taw=1.0"` (header "Taw is adiabatic wall temperature from:
Taw=Tini*(1+0.89(gamma-1)/2*M**2)"): verbatim line ` 1.000000000E+04 1.954528037E-03`. Same at Re_theta = 4000:
` 4.000000000E+03 2.349761780E-03` (my calc 2.349762e-3).

van Driest II vs CFL3D SST-Vm at M = 2 (theory from the TMR file; CFL3D linearly interpolated from its file, my calc):

| Re_theta | van Driest II cf | CFL3D SST-Vm cf | CFL3D/VDII - 1 (my calc) |
|---|---|---|---|
| 4000 | 2.349762e-3 | 2.249506e-3 | -4.3 % |
| 6000 | 2.161279e-3 | 2.090223e-3 | -3.3 % |
| 8000 | 2.041013e-3 | 1.988016e-3 | -2.6 % |
| 10000 | 1.954528e-3 | 1.914545e-3 | -2.0 % |
| 13000 | 1.859713e-3 | 1.834219e-3 | -1.4 % |

So a verified SST code lands 1-4 % below van Driest II on this case; the B1 tolerance of 10 % is reachable.

**Re_x form (my calc, secondary).** A public review gives White's Re_x correlation in van Driest II form
(Raje et al., arXiv:2412.13985v2, Appendix A), URL https://arxiv.org/pdf/2412.13985. Checked on the rendered page:
"and C_f,in vs Re_x,in correlation by: White: C_f,in = 0.455 / (F_c ln^2(0.06 Re_x F_x)) ; F_x = F_theta / F_c. (A6)",
"Re_x = (1/F_x) Re_x,in" (A2), and "van Driest II : F_theta = mu_e/mu_w" (A13). As printed, the left side of (A6) is
labelled C_f,in but the expression already contains 1/F_c, so it is the compressible C_f. The appendix also uses
r = 0.9 ("The recovery factor r is taken to be 0.9") and prints (A11) as "a = (r (gamma-1)/2 M_e^2 T_e/T_aw)" without
the 1/2 power. Take a and b from the TMR page, not from this appendix.
With F_x = 0.678768/1.449398 = 0.468311 (my calc): cf = 0.455/(F_c ln^2(0.06 Re_x F_x)) gives
Re_x = 1e6: 2.992e-3; 5e6: 2.234e-3; **1e7: 1.994e-3**; 2e7: 1.791e-3.
Do not mix the two forms: integrating the momentum equation dRe_theta/dRe_x = cf/2 with the KS form from the
leading edge (my calc) puts Re_theta = 10,000 at Re_x ~ 8.46e6, where the Re_x form gives 2.049e-3, i.e. 5 % above
the KS-based 1.955e-3. That 5 % is the spread between the incompressible correlations. For B1 compare on Re_theta
(integrate theta from the CFD profile, as the TMR does).

Mean (plate-averaged) van Driest II, for drag rather than local friction: W.H. Mason's FRICTION notes
(https://archive.aoe.vt.edu/mason/Mason_f/CAtxtAppD5.pdf, pp. D-33 to D-35) take "the so-called van Driest II
Method" from "NASA TN D-6945, "Charts for Predicting Turbulent Skin Friction From the Van Driest Method (II)"",
with "turbulent flow recovery factor, r = .88" and "edge temperature, Te = 222 (K)", Keyes viscosity law, and solve
".242/sqrt(CF_bar) = log(Re_x_bar CF_bar)" then "CF = CF_bar/Fc". (my calc) M = 2 adiabatic, Re_x = 1e7: CF = 2.315e-3 (mean).

**(my calc) y+ on the 545 x 385 grid for the M = 2 case:** y+ = dy Re_unit sqrt((cf/2)(T_w/T_inf)) / (nu_w/nu_inf),
with nu_w/nu_inf = (T_w/T_inf)/F_Re_theta = 1.712/0.678768 = 2.522. With dy = 5e-7, Re_unit = 15e6:
y+ = 0.130 (Re_theta 4000), 0.120 (10,000), 0.118 (13,000). The coarser TMR grids roughly double the first spacing
per level, so keep at least the 273 x 193 level for y+ below about 0.3.

---------------------------------------------------------------------------------------------------------------------

## 2. Laminar compressible flat plate (B2): cf sqrt(Re_x) vs Mach, adiabatic wall

I found no public page that quotes White's compressible-laminar table. What I found and used:

### 2.1 Public sources

(a) Eckert reference-temperature / Chapman-Rubesin form as given by White (1974), quoted in Mason's FRICTION notes,
URL https://archive.aoe.vt.edu/mason/Mason_f/CAtxtAppD5.pdf (pp. D-32, D-33), verbatim:
> "The approach used is known as the Eckert Reference Temperature Method, and this particular version is the one given
> by F.M. White in Viscous Fluid Flow, McGraw-Hill, New York, 1974, pp. 589-590."
> "First, assumptions are made for the fluid properties: Prandtl number, Pr = 0.72, Recovery factor, r = Pr^1/2,
> specific heat ratio, gamma = 1.4, and edge temperature, Te = 390 (R)."
> "T*/Te ~= .5 + .039 Me^2 + 0.5 (Tw/Te)"
> "The Chapman-Rubesin constant based on the reference temperature and Sutherland's viscosity law is then computed from:
> C* = (T*/Te)^1/2 (1 + K/Te)/(T*/Te + K/Te) where K = 200 R for air."
> "Finally, the local friction coefficient (tau_w/q) is found from the standard Blasius formula, with C* added,
> Cf = .664 sqrt(C*)/sqrt(Re_x)" and "CF = 2Cf".

(b) NACA TN 2597 (Van Driest, 1952), public domain, https://ntrs.nasa.gov/citations/19930083425
(PDF https://ntrs.nasa.gov/api/citations/19930083425/downloads/19930083425.pdf):
> "The Prandtl number was taken at 0.75, the specific heat was held constant, and the Sutherland law of
> viscosity-temperature variation was assumed to represent the viscosity data starting with an initial ambient
> temperature of -67.6 F."
> Figure 3 caption: "Mean skin-friction coefficient for laminar boundary layer of a compressible fluid flowing along a
> flat plate. Prandtl number, 0.75; theta = 0.505." (theta = Sutherland constant / free-stream temperature.)
The report gives this as a plot only (C_F sqrt(Re) vs M up to 20, curve "INSULATED FLOW"). My read-off of the
scanned plot (about +-0.01): C_F sqrt(Re) ~ 1.27 at M = 2 and ~ 1.22 at M = 3, i.e. local cf sqrt(Re_x) = C_F
sqrt(Re)/2 ~ 0.635 and ~ 0.61.

(c) NACA TN 2499 (Klunker and McLean, real-gas properties), https://ntrs.nasa.gov/citations/19930083353:
> "At a Mach number of 5 for example, the skin friction decreases from the Mach number 1 value by approximately 18
> percent for zero heat transfer"
(Conditions: "The free-stream temperature T1 was taken as 392.7 Rankine", Pr about 0.73, measured c_p, mu, k.)

### 2.2 Numbers (my calc)

Method A, exact compressible similarity solution (Illingworth-Levy variables), my code:
(C f'')' + f f'' = 0 ; (C/Pr g')' + f g' + C (gamma-1) M^2 (f'')^2 = 0 ; C = rho mu/(rho_e mu_e) =
g^(1/2)(1+s)/(g+s) (Sutherland, s = S/T_e) ; f(0) = f'(0) = 0, g'(0) = 0 (adiabatic), f'(inf) = 1, g(inf) = 1;
cf sqrt(Re_x) = sqrt(2) C_w f''(0). Checks: M = 0 gives 0.66411 (Blasius 0.664); with C = 1 it gives 0.66411 at
every Mach number and recovery factor 0.8477 at Pr = 0.72 (the Chapman-Rubesin / Howarth-Dorodnitsyn limit);
eta_max 10/12/16 gives identical values.

Method B, the Eckert/White formula quoted in 2.1(a).

| M | T_aw/T_e (A) | cf sqrt(Re_x), A, Pr 0.72, T_e 390 R (216.7 K), S 198.6 R | cf sqrt(Re_x), B, T_e 390 R | cf sqrt(Re_x), A, Pr 0.72, T_e 300 K, S 110.4 K | cf sqrt(Re_x), B, T_e 540 R |
|---|---|---|---|---|---|
| 0 | 1.0000 | 0.6641 | 0.6640 | 0.6641 | 0.6640 |
| 1 | 1.1694 | 0.6575 | 0.6573 | 0.65505 | - |
| **2** | 1.6766 | **0.6381** | 0.6373 | **0.6305** | 0.6293 |
| 2.5 | 2.0559 | 0.6247 | 0.6233 | 0.6147 | - |
| **3** | 2.5184 | **0.6099** | 0.6076 | **0.5978** | 0.5946 |
| 4 | 3.6920 | 0.5785 | 0.5741 | 0.5634 | - |
| 5 | 5.1952 | 0.5478 | 0.5412 | 0.5310 | - |

Cross-checks:
* TN 2597 conditions (Pr 0.75, s = 0.505) in my solver: mean C_F sqrt(Re) = 1.2751 (M 2), 1.2178 (M 3), against the
  plot read-off of about 1.27 and 1.22.
* M 5 vs M 1 drop in my solver: 1 - 0.5478/0.6575 = 16.7 %, against "approximately 18 percent" in TN 2499 (real gas).
* A Chapman-Rubesin estimate that takes C at the wall (0.664 sqrt(C_w)) is too low: 0.628 at M = 2, T_e 390 R
  (my calc). Use the similarity value or C at the Eckert reference temperature.
* The answer depends on the freestream temperature through Sutherland's law: 1.2 % lower at T_e = 300 K than at
  216.7 K for M = 2. Run SU2 and OpenFOAM at the same T_inf and compare with the matching column.

---------------------------------------------------------------------------------------------------------------------

## 3. Turek-Hron FSI benchmark (B14): FSI2 and FSI3

Source used: the authors' own FEATFLOW benchmark pages (TU Dortmund). The authors' PDF link on the group's paper list,
`http://www.mathematik.tu-dortmund.de/lsiii/cms/papers/TurekHron2006.pdf`, now redirects to a 404 page, so I used
the FEATFLOW pages and their reference data files:
* https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark.html (www.featflow.de redirects here)
* .../fsi_benchmark/fsi_definitions.html, .../fsi_quantities.html, .../fsi_tests/fsi_fsi_tests.html, .../fsi_reference.html

Original reference: Turek, S., Hron, J. (2006), "Proposal for Numerical Benchmarking of Fluid-Structure Interaction
between an Elastic Object and Laminar Incompressible Flow", in Bungartz & Schaefer (eds), Fluid-Structure Interaction,
LNCSE 53, Springer, pp. 371-385, https://doi.org/10.1007/3-540-34596-5_15 (paywalled, not downloaded).

### 3.1 Geometry and boundary conditions (fsi_definitions.html)

> "The domain dimensions are: length L=2.5, height H=0.41. The circle center is positioned at C=(0.2,0.2) (measured from
> the left bottom corner of the channel) and the radius is r=0.05. The elastic structure bar has length l=0.35 and
> height h=0.02, the right bottom corner is positioned at (0.6,0.19), and the left end is fully attached to the fixed
> cylinder. The control points are A(t), fixed with the structure with A(0)=(0.6,0.2), and B=(0.15,0.2)."

(The table on the same page lists "reference point | B | (0.2,0.2)"; the text value (0.15, 0.2), the upstream point
of the cylinder, is the one other implementations use (e.g. feelpp, "B | point coordinates | (0.15, 0.2)"). Units m.)

> "A parabolic velocity profile is prescribed at the left channel inflow v^f(0,y)=1.5 U_bar y(H-y)/(H/2)^2 = 1.5 U_bar
> (4.0/0.1681) y(0.41-y), such that the mean inflow velocity is U_bar and the maximum of the inflow velocity profile is
> 1.5 U_bar."
> "In this proposal, we set the reference pressure at the outflow to have zero mean value."
> "The no-slip condition is prescribed for the fluid on the other boundary parts. i.e. top and bottom wall, circle and
> fluid-structure interface"
> Start-up: "v^f(t,0,y) = v^f(0,y) (1-cos(pi/2 t))/2 if t<2.0 ; v^f(0,y) otherwise"
> Solid: St. Venant-Kirchhoff, "S^s = lambda^s (tr E) I + 2 mu^s E"; fluid: incompressible Newtonian.
Gravity: only in the structural-only tests - fsi_csm_tests.html: "The structural tests are computed only for the
elastic beam (without the surrounding fluid) adding the gravitational force only(!) on the structural part".

### 3.2 Parameters (fsi_tests/fsi_fsi_tests.html, "Parameter settings for the full FSI benchmarks")

| Parameter | FSI1 | FSI2 | FSI3 | Verbatim row |
|---|---|---|---|---|
| rho^s [1e3 kg/m^3] | 1 | 10 | 1 | "rho^s [10^3 kg/m^3] | 1 | 10 | 1" |
| nu^s (Poisson) | 0.4 | 0.4 | 0.4 | "nu^s | 0.4 | 0.4 | 0.4" |
| mu^s [1e6 kg/(m s^2)] | 0.5 | 0.5 | 2.0 | "mu^s [10^6 kg/ms^2] | 0.5 | 0.5 | 2.0" |
| rho^f [1e3 kg/m^3] | 1 | 1 | 1 | "rho^f [10^3 kg/m^3] | 1 | 1 | 1" |
| nu^f [1e-3 m^2/s] | 1 | 1 | 1 | "nu^f [10^-3 m^2/s] | 1 | 1 | 1" |
| U_bar [m/s] | 0.2 | 1 | 2 | "U_bar [m/s] | 0.2 | 1 | 2" |
| beta = rho^s/rho^f | 1 | 10 | 1 | "beta=rho^s/rho^f | 1 | 10 | 1" |
| Ae = E^s/(rho^f U_bar^2) | 3.5e4 | 1.4e3 | 1.4e3 | "Ae=E^s/(rho^f U_bar^2) | 3.5 x 10^4 | 1.4 x 10^3 | 1.4 x 10^3" |
| Re = U_bar d/nu^f | 20 | 100 | 200 | "Re=U_bar d/nu^f | 20 | 100 | 200" |

(Symbols are image alt-texts on the page.) **(my calc)** E = 2 mu (1+nu): FSI2 1.4e6 Pa, FSI3 5.6e6 Pa;
lambda = nu E/((1+nu)(1-2nu)): 2.0e6 Pa (FSI2), 8.0e6 Pa (FSI3); peak inflow 1.5 U_bar = 1.5 m/s (FSI2), 3.0 m/s (FSI3).

### 3.3 Quantities (fsi_quantities.html)

> "Forces exerted by the fluid on the whole submerged body, i.e. lift and drag forces acting on the cylinder and the
> beam structure together"
> "The mean value and amplitude are computed from the last period of the oscillations by taking the maximum and minimum
> values, then the mean value is taken as average of the min/max values, and the amplitude is the difference of the
> max/min from the mean: mean = 1/2 (max + min), amplitude = 1/2 (max - min)"
> "frequency = 1/T ... or by using fourier analysis on the periodic data and taking the lowest significant frequency
> present in the spectrum."
Values are written "mean ± amplitude [frequency in Hz]"; displacements in m (or x 10^-3 m where stated), forces per
unit depth.

### 3.4 Reference values

(a) The 2006 values (the ones most papers quote). They are still on the FEATFLOW FSI-tests page, inside an HTML
comment marked `<!-- old values`, columns "lev. | ux of A [ x 10^-3 ] | uy of A [ x 10^-3 ] | drag | lift". Finest level (4),
verbatim, from view-source of https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_fsi_tests.html:

| Case (time step) | ux(A) [1e-3 m] | uy(A) [1e-3 m] | drag [N/m] | lift [N/m] |
|---|---|---|---|---|
| FSI2, 2nd block of "Δt=0.002, Δt=0.001" (= dt 0.001, my reading of the order) | "-14.58 ± 12.44 [3.8]" | "1.23 ± 80.6 [2.0]" | "208.83 ± 73.75 [3.8]" | "0.88 ± 234.2 [2.0]" |
| FSI2, 1st block (= dt 0.002) | "-14.58 ± 12.37 [3.8]" | "1.25 ± 80.7 [2.0]" | "201.29 ± 67.61 [3.8]" | "0.97 ± 233.2 [2.0]" |
| FSI3, 2nd block of "Δt=0.001, Δt=0.0005" (= dt 0.0005) | "-2.69 ± 2.53 [10.9]" | "1.48 ± 34.38 [5.3]" | "457.3 ± 22.66 [10.9]" | "2.22 ± 149.78 [5.3]" |
| FSI3, 1st block (= dt 0.001) | "-2.85 ± 2.56 [10.9]" | "1.53 ± 34.35 [5.3]" | "459.8 ± 20.00 [10.9]" | "1.51 ± 148.76 [5.3]" |

The FSI3 2006 row is confirmed by two independent public pages:
feelpp, https://feelpp.github.io/toolbox/toolboxes/latest/fsi/TurekHron/index.html, row [TurekHron]: "-2.69 ± 2.53 [10.9] |
1.48 ± 34.38 [5.3] | 457.3 ± 22.66 [10.9] | 2.22 ± 149.78 [5.3]"; and arXiv:2008.09687 Table 5 ("Turek & Hron
reference"): "457.3 ± 22.66  10.9  2.22 ± 149.78  5.3" (https://arxiv.org/pdf/2008.09687).

(b) The current FEATFLOW tables (refined, shown on the page), finest level "4+0 | 15872 | 304128" (elements, dof), verbatim:

| Case | Caption | ux(A) [m] | uy(A) [m] | drag | lift |
|---|---|---|---|---|---|
| FSI2 | "Results for FSI2 with timestep Δ=0.0005" | "-1.485e-2 ± 1.270e-2 [3.86]" | "1.30e-3 ± 8.16e-2 [1.93]" | "2.1506e+2 ± 7.765e+1 [3.86]" | "6.1e-1 ± 2.378e+2 [1.93]" |
| FSI2 | "... Δ=0.01" | "-1.487e-2 ± 1.273e-2 [3.86]" | "1.24e-3 ± 8.17e-2 [1.93]" | "2.1518e+2 ± 7.778e+1 [3.86]" | "8.7e-1 ± 2.380e+2 [1.93]" |
| FSI3 | "Results for FSI3 with timestep Δ=0.00025" | "-2.88e-3 ± 2.72e-3 [10.93]" | "1.47e-3 ± 3.499e-2 [5.46]" | "4.605e+2 ± 2.774e+1 [10.93]" | "2.50 ± 1.5391e+2 [5.46]" |
| FSI3 | "... Δ=0.0005" | "-2.86e-3 ± 2.70e-3 [10.92]" | "1.45e-3 ± 3.490e-2 [5.46]" | "4.602e+2 ± 2.747e+1 [10.92]" | "2.37 ± 1.5375e+2 [5.46]" |

(The page also has an FSI2 table captioned "Δ=0.02"; I quote it but do not rely on it.) solids4foam uses these
refined values as its reference ("Table 2 gives the Featflow reference values [4]"; FSI2 u_x "-14.85 ± 12.70 [3.86]",
FSI3 drag "460.5 ± 27.7 [10.93]"; https://www.solids4foam.com/tutorials/more-tutorials/fluid-solid-interaction/TurekHron2006.html),
and so does feelpp ([TurekHron2] row "-2.88 ± 2.72 [10.9] | 1.47 ± 34.99 [5.5] | 460.5 ± 27.74 [10.9] | 2.50 ± 153.91 [5.5]").

(c) Reference time series (fsi_reference.html): "FSI2 ... ref_fsi2.point", "FSI3 ... ref_fsi3.point"; columns
"1 | time", "5 | drag on beam", "6 | lift on beam", "7 | drag on cylinder", "8 | lift on cylinder", "11 | Ux (x-displacement
of point A)", "12 | Uy (y-displacement of point A)"; files .../media/fsi/data/fsi2/0p0005/ref_fsi2.point (dt 0.0005,
t = 10.0-14.62 s) and .../media/fsi/data/fsi3/0p00025/ref_fsi3.point (dt 0.00025, t = 5.0-6.44 s). **(my calc)**
statistics over the last full uy period (drag = col5+col7, lift = col6+col8; frequency from zero up-crossings of the
last 4 periods):

| Case | ux(A) [m] | uy(A) [m] | drag | lift |
|---|---|---|---|---|
| FSI2 | -1.4853e-2 ± 1.2717e-2 [3.86] | 1.2535e-3 ± 8.1656e-2 [1.93] | 215.09 ± 77.62 [3.86] | 0.75 ± 237.66 [1.93] |
| FSI3 | -2.8654e-3 ± 2.7036e-3 [10.95] | 1.4511e-3 ± 3.4916e-2 [5.47] | 460.31 ± 27.51 [10.95] | 2.46 ± 153.53 [5.47] |

These agree with table (b). The 2006 values (a) differ from the refined ones by up to about 20 % in the drag
amplitude (FSI3 22.66 vs 27.74) and about 3 % in the frequency (5.3 vs 5.46 Hz).
Recommendation: use table (b) / the .point files as reference and quote (a) as the historical values.
The lift mean and the uy mean are small differences of large numbers; judge them by absolute error, not percent.

---------------------------------------------------------------------------------------------------------------------

## 4. Cracks with curved fronts (B15): penny-shaped and elliptical cracks, exact K_I

### 4.1 Penny-shaped (circular) crack, radius a, infinite solid, remote tension sigma normal to the crack

K_I = (2/pi) sigma sqrt(pi a) = 2 sigma sqrt(a/pi), constant along the front.

* Wikipedia "Stress intensity factor", section "Penny-shaped crack in an infinite domain", https://en.wikipedia.org/wiki/Stress_intensity_factor :
  > "The stress intensity factor at the tip of a penny-shaped crack of radius a in an infinite domain under uniaxial
  > tension sigma is K_I = (2/pi) sigma sqrt(pi a)."
* Saouma, Notes in Fracture Mechanics (U. Colorado, 2022, CC BY-NC-SA, author-hosted), lecture notes ch. 4 p. 66
  (PDF page 898), https://ceae.colorado.edu/~saouma/files/Fracture-Mechanics-Saouma.pdf :
  > "If a = b then we have a "penny-shape' circular crack and Eq. 4.17 reduces to K_I = (2/pi) sigma sqrt(pi a) (4.21)"

**(my calc)** sigma = 100 MPa, a = 5 mm: K_I = 2 * 100 * sqrt(0.005/pi) = **7.979 MPa sqrt(m)** (2/pi = 0.636620).

### 4.2 Elliptical crack (Irwin 1962), semi-axes a <= c, infinite solid, remote tension

Exact solution (Irwin 1962, from the Green and Sneddon 1950 stress field):
K_I(phi) = sigma sqrt(pi a) / E(k) * [ (a/c)^2 cos^2 phi + sin^2 phi ]^(1/4),
E(k) = int_0^(pi/2) sqrt(1 - k^2 sin^2 theta) d theta, k^2 = 1 - (a/c)^2,
phi = parametric angle from the major axis (x = c cos phi, y = a sin phi); maximum at phi = 90 deg (ends of the minor
axis), minimum at phi = 0 (ends of the major axis).

Sources (verbatim):
* NASA TM-83200, Newman & Raju, "Stress-Intensity Factor Equations for Cracks in Three-Dimensional Finite Bodies",
  August 1981 (public domain), https://ntrs.nasa.gov/api/citations/19810023035/downloads/19810023035.pdf :
  > "One of these, an elliptical crack in an infinite solid subjected to uniform tension, was derived by Irwin [1] using
  > an exact stress analysis by Green and Sneddon [2]." (PDF page 5)
  > "K_I = S sqrt(pi a/Q) F(a/t, a/c, R/t, phi) (1) where Q is the shape factor for an ellipse and is given by the square
  > of the complete elliptic integral of the second kind [2]." (printed p. 6)
  > "Q = 1 + 1.464 (a/c)^1.65 for a/c <= 1 (2a)" ... "The maximum error in the stress-intensity factor by using these
  > equations for Q was about 0.13 percent for all values of a/c." (printed p. 7)
  > Embedded crack: "K_I = S sqrt(pi a/Q) F_e(a/c, a/t, c/b, phi) (3)" (printed p. 8)
  > "The function f_phi was taken from the exact solution for an embedded elliptical crack in an infinite solid [1]"
  > and "f_phi = [(a/c)^2 cos^2 phi + sin^2 phi]^(1/4) (10)" (printed p. 9)
  (The equations were read from the rendered page images because the OCR text layer of this scan is garbled.)
  > Ref. [1]: "Irwin, G. R.: The Crack Extension Force for a Part-Through Crack in a Plate, ASME, J. Appl. Mechs., Vol. 29,
  > No. 4, 1962, pp. 651-654." Ref. [2]: "Green, A. E.; and Sneddon, I. N.: The Distribution of Stress in the
  > Neighborhood of a Flat Elliptical Crack in an Elastic Solid, Proc. Cambridge Phil. Soc., Vol. 47, 1950, pp. 159-164."
  (With a/t -> 0 and c/b -> 0, F_e reduces to f_phi, eqs. (5)-(10); this is the infinite-solid case.)
* Saouma notes (URL above), p. 66, eqs. (4.17)-(4.23), notation a = semi-major, b = semi-minor, theta from the major axis:
  > "Irwin, (Irwin, 1962) proposed the following solution for the elliptical crack, with x = a cos theta and y = b sin
  > theta: K_I(theta) = (1/Phi_0) (sin^2 theta + (b^2/a^2) cos^2 theta)^(1/4) sigma sqrt(pi b) (4.17) where Phi_0 is a
  > complete elliptical integral of the second kind Phi_0 = int_0^(pi/2) sqrt(1 - ((a^2-b^2)/a^2) sin^2 theta) d theta
  > (4.18) = sqrt(Q) (4.19)"
  > "At the end of the minor axes, theta = pi/2 the stress intensity factor is maximum: (K_I)_theta=pi/2 = sigma sqrt(pi b)/Phi_0
  > = sigma sqrt(pi b/Q) (4.22)"; "(K_I)_theta=0 = sigma sqrt(pi b^2/a)/Phi_0 (4.23)"

**Worked numbers for a/c = 0.5 (my calc):** k^2 = 0.75, k = 0.866025, **E(k) = 1.2110560276** (scipy `ellipe(0.75)`,
same to 10 digits by quadrature); Q = E^2 = 1.466657; Newman-Raju Q = 1 + 1.464 * 0.5^1.65 = 1.466489 (-0.011 %).

| phi (deg) | f_phi | K_I / (sigma sqrt(pi a)) |
|---|---|---|
| 0 (major-axis end) | 0.707107 | **0.583876** |
| 30 | 0.813288 | 0.671553 |
| 45 | 0.889140 | 0.734185 |
| 60 | 0.949414 | 0.783956 |
| 90 (minor-axis end) | 1.000000 | **0.825726** |

Example (my calc): sigma = 100 MPa, a = 5 mm, c = 10 mm: sigma sqrt(pi a) = 12.5331 MPa sqrt(m);
K_I,max = **10.349 MPa sqrt(m)** (phi = 90 deg), K_I,min = **7.318 MPa sqrt(m)** (phi = 0).
Checks: a/c = 1 gives E = pi/2 and K_I = (2/pi) sigma sqrt(pi a), the penny result; a/c -> 0 gives E -> 1 and
K_I -> sigma sqrt(pi a) at phi = 90 deg (through crack).

---------------------------------------------------------------------------------------------------------------------

## 5. Battery second solver (B7): SINTEF BattMo vs PyBaMM, Chen 2020 (LG M50)

### 5.1 Does BattMo ship the Chen 2020 LG M50 set? Yes, in both the MATLAB and the Julia/Python versions.

* MATLAB BattMo (MRST-based), https://github.com/BattMoTeam/BattMo, file `Documentation/parsets.rst`:
  > "The following parameter sets are available directly through the installation. They are convenient for testing.
  > They are listed in the directory ParameterSets." Table row: "Chen et al | 2020 | Chen2020DevelopmentModels | Chen2020"
  Files: `ParameterData/ParameterSets/Chen2020/chen2020_lithium_ion_battery.json` (+ electrolyte, separator, interface
  JSONs). Its key values equal PyBaMM's Chen2020: "referenceDiffusionCoefficient": 3.3e-14, "particleRadius":
  5.86e-06 (negative), 4e-15 and 5.22e-06 (positive), "volumeFraction": 0.75 / 0.665, "lowerCutoffVoltage": 2.5.
* BattMo.jl, https://github.com/BattMoTeam/BattMo.jl, file `src/input/defaults/cell_parameters/chen_2020.json`:
  > "Title": "Chen2020", "Source": "https://doi.org/10.1149/1945-7111/ab9050", "Description": "Parameter set of a
  > cylindrical 21700 commercial cell (LGM50), for an electrochemical pseudo-two-dimensional (P2D) model, after
  > calibration. SEI parameters are from Bolay2022: https://doi.org/10.1016/j.powera.2022.100083 ."
  > "Name": "LG INR 21700 M50", "ElectrodeGeometricSurfaceArea": 0.1027, "NominalVoltage": 3.71, "NominalCapacity": 4.8
* PyBaMM's own set, for comparison (https://github.com/pybamm-team/PyBaMM/blob/main/packages/pybamm/src/pybamm/input/parameters/lithium_ion/Chen2020.py):
  `"Nominal cell capacity [A.h]": 5.0`, `"Current function [A]": 5.0`, `"Lower voltage cut-off [V]": 2.5`,
  `"Upper voltage cut-off [V]": 4.2`, `"Initial concentration in negative electrode [mol.m-3]": 29866.0`,
  `"Initial concentration in positive electrode [mol.m-3]": 17038.0`, `"Electrode height [m]": 0.065`,
  `"Electrode width [m]": 1.58`, `"Ambient temperature [K]": 298.15`.

Differences to fix before comparing (my calc / my reading):
* Area: 0.065 * 1.58 = 0.1027 m^2, same in both.
* Nominal capacity: BattMo.jl 4.8 Ah vs PyBaMM 5.0 Ah. BattMo.jl's DRate is relative to its computed theoretical
  capacity (next bullet), so set the current explicitly (5 A) instead of using C-rates.
* BattMo.jl BPX page (https://github.com/BattMoTeam/BattMo.jl/blob/main/docs/src/manuals/user_guide/bpx.md):
  > "The current of a DRate or CRate protocol is relative to the theoretical capacity that BattMo computes from the cell
  > parameters (compute_cell_theoretical_capacity), not to the BPX "Nominal cell capacity [A.h]"."
* Initial state: BattMo.jl stoichiometry at SOC 100 % is 0.9014 (negative) and 0.27 (positive); 29866/33133 = 0.9014
  and 17038/63104 = 0.2700, so InitialStateOfCharge = 1.0 reproduces PyBaMM's initial concentrations. The default
  `cc_discharge` protocol uses 0.99.
* Voltage window: default `cc_discharge` is 2.4-4.1 V; PyBaMM Chen2020 uses 2.5-4.2 V.
* Possible copy slip in BattMo.jl: the positive electrode `"VolumetricSurfaceArea": 383959.0` equals the negative
  value 3*0.75/5.86e-6 = 383,959. For the positive electrode 3*eps/R = 3*0.665/5.22e-6 = 382,184 (-0.46 %). Check
  this before attributing a small voltage offset to the solver.
* SEI and ramp-up: the BattMo.jl set carries Bolay SEI parameters, but the default model settings leave SEI out.
  `src/input/defaults/model_settings/p2d.json`: "Default model settings for a P2D simulation including a current ramp
  up, excluding current collectors and SEI effects." with `"RampUp": "Sinusoidal"`. PyBaMM applies the current as a
  step, so ignore the first seconds of the curve or switch the ramp off when comparing.

### 5.2 Installing PyBattMo and running a constant-current discharge

PyBattMo README (https://github.com/BattMoTeam/PyBattMo):
> "PyBattMo is a Python wrapper around the Julia-based BattMo.jl."
> "To install PyBattMo, use the following pip command: pip install battmo"
> Example: `from battmo import *` / `model = LithiumIonBattery()` /
> `cell_parameters = load_cell_parameters(from_default_set = "chen_2020")` /
> `cycling_protocol = load_cycling_protocol(from_default_set = "cc_discharge")` /
> `sim = Simulation(model, cell_parameters, cycling_protocol)` / `output = solve(sim)` /
> `df = to_pandas(output.time_series)` (columns "Time", "Voltage")
> "Important tip: run the examples within a notebook ... Julia compiles the functions and objects that you use when
> you first run a code."

PyPI (https://pypi.org/project/battmo/, JSON API checked 2026-12-10): latest `battmo 0.2.3` (uploaded 2025-11-14),
`requires_python: >=3.9`, `requires_dist: ['juliacall>=0.9', 'numpy<3.0.0,>=1.13.0', 'juliapkg>=0.1', 'pandas>=2.3']`.
The rate is set like this in the docs (`docs/src/manuals/pybattmo/examples.md`):
`cycling_protocol["LowerVoltageLimit"] = 2.25` / `cycling_protocol["DRate"] = 0.5`.

Default CC protocol, `src/input/defaults/cycling_protocols/cc_discharge.json` in BattMo.jl:
> "Protocol": "CC", "InitialStateOfCharge": 0.99, "InitialControl": "discharging", "DRate": 0.5,
> "LowerVoltageLimit": 2.4, "UpperVoltageLimit": 4.1

### 5.3 Published BattMo vs PyBaMM comparison

There is no peer-reviewed paper with numbers. The BattMo paper (Raynaud et al., "BattMo - Battery Modelling
Toolbox", arXiv:2512.17933v2, https://arxiv.org/abs/2512.17933) mentions PyBaMM only under "State of the field".
The 2025 open-source suite comparison (Diaz Aguilar et al., IFAC PapersOnLine 59-5, open access) compares
"PyBaMM and TOOFAB", not BattMo. The only quantitative BattMo vs PyBaMM comparison is in the BattMo (MATLAB)
repository, and it is a test that is run automatically:

* `Examples/Advanced/runChen2020.m` (https://github.com/BattMoTeam/BattMo/blob/main/Examples/Advanced/runChen2020.m):
  > "% We use 5 ampere discharge current" `Imax = 5;`
  > `c_ne = 29.866*mol/litre; % initial concentration at negative electrode`
  > `c_pe = 17.038*mol/litre; % initial concentration at positive electrode`
  > "% Make sure BattMo and PyBaMM match" ... `assert(norm(pb - battmo) / norm(pb) < 1e-3);`
  i.e. the relative L2 difference of the voltage curves (1000 points over the PyBaMM time span) is below 0.1 %.
* `Examples/Utilities/loadChenPybammSolution.m` stores the PyBaMM result and the script that made it:
  > `param = pybamm.ParameterValues(chemistry=pybamm.parameter_sets.Chen2020)` ...
  > `param['Current function [A]'] = 5 * DRate` ... `model = pybamm.lithium_ion.DFN()` ...
  > `u = sol['Terminal voltage [V]'].entries`
  Stored arrays: `t` from `0.` to `0.98698049` h, `u` from `4.03250458` to `2.50000026` V.
  **(my calc)** discharge capacity to 2.5 V at 5 A = 5 * 0.98698 = **4.935 Ah**; interpolated voltage 3.7397 V at
  0.25 h, 3.5064 V at 0.5 h, 3.3080 V at 0.75 h. (This was made with an older PyBaMM API; re-run the current PyBaMM
  before using these numbers as a pass/fail target.)
* `Documentation/soliddiffusion.rst`:
  > "In the script runChen2020, we compare the two diffusion models in addition to the solution produced by PyBaMM for
  > the Chen dataset ... We observe also a good agreement between BattMo and PyBaMM."

Plan for B7 (my suggestion): PyBattMo `chen_2020` with the default `p2d` settings (no SEI), InitialStateOfCharge 1.0, 5 A constant current (DRate =
5 A / theoretical capacity), 2.5 V cut-off, 298.15 K; PyBaMM DFN Chen2020, 5 A. Compare capacity to 2.5 V and the
voltage curve, with the BattMo test's < 0.1 % L2 as the target. The 4.935 Ah and the three voltages above are the
stored PyBaMM values.

---------------------------------------------------------------------------------------------------------------------

## 6. NASA TMR SST page: reference version and wall boundary condition for omega

URL: https://tmbwg.github.io/turbmodels/sst.html

Reference ("standard") version:
> "The first version listed (SST) is considered "standard". It is the original published version."
> "The reference for the standard implementation of the Menter SST model is: Menter, F. R., "Two-Equation Eddy-Viscosity
> Turbulence Models for Engineering Applications," AIAA Journal, Vol. 32, No. 8, August 1994, pp. 1598-1605"
> Eddy viscosity (standard SST uses vorticity): "mu_t = rho a_1 k / max(a_1 omega, Omega F_2)".
> "Note that it is generally recommended to use a production limiter (see Menter ... AIAA Paper 93-2906 ...). In this
> reference, the term P in the k-equation is replaced by: min(P, 20 beta* rho omega k)"

Variants on the page:
* SST-V / SST-Vm (Menter NASA TM 103975, 1992): "P = mu_t Omega^2 - (2/3) rho k delta_ij du_i/dx_j"; "Note 2: When the
  (2/3) rho k delta_ij term is ignored in tau_ij in the momentum and energy equations and the production term is
  approximated by P = mu_t*(Omega^2), a modified naming convention should be employed: (SST-Vm)."
  **The TMR flat-plate verification data (Section 1) are SST-Vm**: "Previously on this page the results were reported
  as SST-V solutions, but more properly they should be referred to as SST-Vm."
* SST-2003 (Menter, Kuntz & Langtry 2003): "The main change is in the definition of eddy viscosity, which uses the
  strain invariant rather than magnitude of vorticity in its definition: mu_t = rho a_1 k / max(a_1 omega, S F_2)";
  "the production limiter is used for both k and omega equations, and the constant is changed from 20 to 10";
  "CD_k_omega = max(2 rho sigma_omega2 (1/omega) dk/dx_j domega/dx_j, 10^-10)"; "gamma_1 = 5/9, gamma_2 = 0.44";
  plus the corrected typo: the omega production should read "alpha P~_k / nu_t", not "alpha rho S^2".
* SST-m (most common): "(SSTm) (most common) - when the (2/3) rho k delta_ij term is IGNORED in tau_ij in the momentum and
  energy equations, and the production term is APPROXIMATED by P = mu_t S^2."

Boundary conditions (equation alt-texts, markup simplified; the farfield-omega alt-text has unbalanced braces in the
page source; text intro: "The boundary conditions recommended in the original reference are"):
> "omega_wall = 10 \frac{6 \nu}{\beta_1 (\Delta d_1)^2}" ; "k_wall = 0"
> "U_inf/L < omega_farfield < 10 U_inf/L" ; "10^-5 U_inf^2/Re_L < k_farfield < 0.1 U_inf^2/Re_L"
> "where "L is the approximate length of the computational domain," and the combination of the two farfield values
> should yield a freestream turbulent viscosity between 10^-5 and 10^-2 times freestream laminar viscosity."
Constants: "sigma_k1 = 0.85", "sigma_omega1 = 0.5", "beta_1 = 0.075", "sigma_k2 = 1.0", "sigma_omega2 = 0.856",
"beta_2 = 0.0828", "beta* = 0.09", "kappa = 0.41", "a_1 = 0.31".
So the omega wall value is omega_w = 60 nu_w/(0.075 Delta d_1^2) = 800 nu_w/Delta d_1^2 (my arithmetic), with
Delta d_1 the first wall-normal spacing.

What the two solvers in the app actually implement (checked in their source):
* SU2 (https://github.com/su2code/SU2, master): `config_template.cfg`: "% Specify versions/corrections of the SST model
  (V2003m, V1994m, VORTICITY, KATO_LAUNDER, UQ, SUSTAINING, ...)" `SST_OPTIONS= NONE`; `Common/include/option_structure.hpp`:
  `/*--- Default version since v8. ---*/ const bool sst_2003 = found_2003 || found_2003m || default_version;`
  and `const bool sst_m = found_1994m || found_2003m || default_version;`, so the default is **SST-2003m**.
  Wall: `SU2_CFD/src/solvers/CTurbSSTSolver.cpp` smooth wall `solution[0] = 0.0;`
  `solution[1] = 60.0*laminar_viscosity/(density*beta_1*pow(wall_dist,2));`, the TMR condition at the wall node.
  SU2 V&V: "The two main SST models, 1994m and 2003m, are compared against FUN3D and CFL3D. Note that for FUN3D and
  CFL3D, for this case only the 1994m results are available." To match the TMR SST-Vm data exactly, use
  `SST_OPTIONS= V1994m, VORTICITY` (my reading of the option parser; the TMR says SST, SST-V and SST-Vm are nearly
  identical on this plate).
* OpenFOAM-13 `kOmegaSST` (https://github.com/OpenFOAM/OpenFOAM-13/blob/master/src/MomentumTransportModels/momentumTransportModels/Base/kOmegaSST/kOmegaSSTBase.H):
  > "Turbulence model described in: Menter, F. R. & Esch, T. (2001). ... with updated coefficients from Menter, F. R.,
  > Kuntz, M., and Langtry, R. (2003). ... but with the consistent production terms from the 2001 paper as form in the
  > 2003 paper is a typo, see http://turbmodels.larc.nasa.gov/sst.html"; defaults "gamma1 5/9; gamma2 0.44; a1 0.31;
  > b1 1.0; c1 10.0; F3 no;"
  `kOmegaSSTBase.C`: `this->nut_ = a1_*k_/max(a1_*omega_, b1_*F2*sqrt(S2));` and `min(G, (c1_*betaStar_)*this->k_()*this->omega_())`,
  i.e. SST-2003 type (strain in nu_t, limiter 10). The ESI documentation page for v2312
  (https://doc.openfoam.com/2312/tools/processing/models/turbulence/ras/linear-evm/rtm/kOmegaSST/) lists the same
  references and coefficients.
  Wall: `omegaWallFunction` (`.../omegaWallFunction/omegaWallFunctionFvPatchScalarField.C`):
  `const scalar omegaVis = 6*nuw[facei]/(beta1_*sqr(y[facei]));`, set in the wall-adjacent cell with y = cell-centre
  distance (switching to the log value by default: "Based on this the standard switching method is used by default").
  This is not the TMR condition (10 x the value, at the wall). At y+ < 1 both resolve the near-wall omega, but the
  TMR y+ study shows omega models are grid-sensitive, so use y+ ~ 0.1-0.3 for B1.

---------------------------------------------------------------------------------------------------------------------

## 7. Summary table

| Topic | Benchmark chosen | Key numbers | Source |
|---|---|---|---|
| 1 Turbulent compressible plate (B1) | TMR 2DZPH: M 2, Tw/T_inf 1.712 (= T_aw), Re 15e6/unit, T_inf 300 K, 545 x 385 grid; van Driest II with KS, r 0.89 | VDII cf = 1.9545e-3 at Re_theta 10,000 (2.3498e-3 at 4000); F_c 1.4494, F_Re_theta 0.6788 (my calc reproduces the TMR file); CFL3D SST-Vm 1.4-4.3 % below VDII; y+ ~ 0.12 on the finest grid (my calc) | tmbwg.github.io/turbmodels/ZPGflatplateSS_val.html + cf_vandriestII.dat + highmach_cfl3d_cf_sstv.dat |
| 1 (verification) | TMR 2DZP: M 0.2, Re 5e6/unit, 5 grids 35x25-545x385 (816-208,896 cells), avg y+ 0.1-1.7 | SST-Vm cf(x=0.970084) = 2.69085e-3 (CFL3D), 2.69055e-3 (FUN3D); extrapolated ~2.697e-3 (my calc); C_D = 2.8533e-3 / 2.8442e-3; GCI 0.28 % / 0.26 % | tmbwg.github.io/turbmodels/flatplate_sst.html + data files |
| 2 Laminar compressible plate (B2) | Compressible similarity solution, adiabatic, Pr 0.72, Sutherland; cross-checked with Eckert/White (Mason) and NACA TN 2597 | cf sqrt(Re_x) = 0.6381 (M 2), 0.6099 (M 3) at T_e 216.7 K; 0.6305 / 0.5978 at 300 K (my calc); Eckert 0.6373 / 0.6076; TN 2597 plot ~0.635 / ~0.61 | archive.aoe.vt.edu/mason/Mason_f/CAtxtAppD5.pdf; ntrs.nasa.gov/citations/19930083425 |
| 3 FSI (B14) | Turek-Hron FSI2 / FSI3, FEATFLOW refined reference (level 4) | FSI2 ux -1.485e-2 ± 1.270e-2 [3.86], uy 1.30e-3 ± 8.16e-2 [1.93], drag 215.06 ± 77.65, lift 0.61 ± 237.8; FSI3 ux -2.88e-3 ± 2.72e-3 [10.93], uy 1.47e-3 ± 3.499e-2 [5.46], drag 460.5 ± 27.74, lift 2.50 ± 153.91; 2006 values (ux, uy in 1e-3 m) FSI2 -14.58 ± 12.44 / 1.23 ± 80.6 / 208.83 ± 73.75 / 0.88 ± 234.2, FSI3 -2.69 ± 2.53 / 1.48 ± 34.38 / 457.3 ± 22.66 / 2.22 ± 149.78 | wwwold.mathematik.tu-dortmund.de/~featflow/.../fsi_tests/fsi_fsi_tests.html + ref_fsi2/3.point |
| 4 Curved crack fronts (B15) | Penny crack; Irwin elliptical crack, infinite solid | Penny K = (2/pi) sigma sqrt(pi a); ellipse a/c 0.5: E(k) = 1.2110560, K/(sigma sqrt(pi a)) = 0.825726 (minor-axis end), 0.583876 (major-axis end); Q approx. 1.466489 | NASA TM-83200 (ntrs 19810023035); Saouma notes eq. 4.17-4.23; Wikipedia SIF |
| 5 Battery (B7) | BattMo (PyBattMo `pip install battmo` 0.2.3, BattMo.jl `chen_2020`; MATLAB `ParameterSets/Chen2020`) vs PyBaMM DFN Chen2020 | BattMo repo test: 5 A discharge, relative L2 voltage difference vs PyBaMM < 1e-3; stored PyBaMM curve 4.0325 -> 2.5000 V in 0.98698 h = 4.935 Ah (my calc); nominal 4.8 Ah (BattMo.jl) vs 5.0 Ah (PyBaMM) | github.com/BattMoTeam/BattMo (runChen2020.m, loadChenPybammSolution.m); BattMo.jl; PyBattMo README; PyPI |
| 6 TMR SST definition | Standard = SST (Menter 1994); TMR plate data = SST-Vm; SST-2003 is a variant | omega_wall = 10 * 6 nu/(beta_1 Delta d_1^2), beta_1 0.075; k_wall = 0; farfield U/L < omega < 10 U/L; SU2 default SST-2003m with the TMR wall omega; OpenFOAM-13 kOmegaSST is 2003-type with omega = 6 nu/(beta_1 y^2) in the first cell | tmbwg.github.io/turbmodels/sst.html; SU2 and OpenFOAM-13 source |

---------------------------------------------------------------------------------------------------------------------

## 8. Not sourced, caveats, failed sites

* White's compressible-laminar table (Viscous Fluid Flow) is not quoted on any public page I could find. Laminar
  numbers are my similarity solution, cross-checked with White's Eckert formula (via Mason) and the TN 2597 plot read-off.
* The original Turek & Hron 2006 PDF: the authors' link (`.../lsiii/cms/papers/TurekHron2006.pdf`) now returns 404 and
  the Springer chapter is paywalled. The 2006 values here come from the authors' FEATFLOW page source (commented-out
  "old values"), checked against feelpp and arXiv:2008.09687. The FEATFLOW page's "Δ=0.02" caption for FSI2 and its
  B-point table entry (0.2,0.2) look like typos.
* BattMo vs PyBaMM: no peer-reviewed numeric comparison exists that I could find. The < 0.1 % figure is a repository
  test, and its PyBaMM curve came from an older PyBaMM API.
* The Re_x form of van Driest II comes from an arXiv appendix with label and typo issues (Section 1.5). It differs from
  the Re_theta (TMR) form by about 5 %, so use the Re_theta form for pass/fail.
* Sites that failed and were dropped (no archives, caches or user-agent changes used): turbmodels.larc.nasa.gov (TLS
  certificate mismatch; the site has moved to tmbwg.github.io), develop.openfoam.com raw files (GitLab sign-in),
  core.ac.uk (403), hal.science (Anubis bot wall), ftp.lstc.com (certificate not verifiable), TU Dortmund paper PDFs
  (404), Purdue AAE519 notes (404), aeroelasticity.larc.nasa.gov (DNS failure).
* Disclosure: one Wikipedia raw-text fetch was first made by mistake with a custom descriptive User-Agent string. It was
  not blocked and nothing was bypassed. I deleted that copy and re-fetched with the default client; only the second
  copy is used here.

---------------------------------------------------------------------------------------------------------------------

## B15 implementation (2026-12-10/11): numbers added while building the curved-front cracks

The benchmark references themselves are section 4 above (penny: Wikipedia and Saouma 4.21; Irwin's ellipse: NASA
TM-83200 eqs. 1 and 10, Saouma 4.17-4.23; for a/c = 0.5: E(k) = 1.2110560, K/(sigma sqrt(pi a)) = 0.583876 at phi = 0
and 0.825726 at 90 deg). `tests/bench_crack_curved_front.py` first checks that the code reproduces those quoted numbers.
The quotes below were added for this item.

### B15.1 How much a finite block moves K of an embedded crack (Newman & Raju, NASA TM-83200)

Used only to state the size of the finite-block effect in the benchmark (it is not the pass/fail reference). Same
public-domain report as section 4.2, https://ntrs.nasa.gov/api/citations/19810023035/downloads/19810023035.pdf ,
read from the rendered page images (printed pp. 5, 8-10 and 37 = PDF pp. 7, 10-12 and 39), because the scan's text
layer is garbled:
> "The empirical stress-intensity factor equation for an embedded elliptical crack in a finite plate, Figure 2a,
> subjected to tension was obtained by fitting to the finite-element results presented herein (Table 1). To account
> for limiting behavior as a/c approaches zero or infinity, the results of Irwin [1] were also used. The equation is
> K_I = S sqrt(pi a/Q) F_e(a/c, a/t, c/b, phi) (3) for 0 <= a/c <= infinity, c/b < 0.5, and -pi <= phi <= pi provided
> that a/t satisfies: a/t < 1.25 (a/c + 0.6) for 0 <= a/c <= 0.2; a/t < 1 for 0.2 <= a/c <= infinity (4)" (printed p. 8)
> "The function F_e accounts for the influence of crack shape (a/c), crack size (a/t), finite width (c/b), and angular
> location (phi), and was chosen as F_e = [M1 + M2 (a/t)^2 + M3 (a/t)^4] g f_phi f_w (5) The term in brackets gives
> the boundary-correction factors at phi = pi/2 (where g = f_phi = 1). The function f_phi was taken from the exact
> solution for an embedded elliptical crack in an infinite solid [1] and f_w is a finite-width correction factor. The
> function g is a fine-tuning curve-fitting function. For a/c <= 1: M1 = 1 (6) M2 = 0.05 / (0.11 + (a/c)^(3/2)) (7)
> M3 = 0.29 / (0.23 + (a/c)^(3/2)) (8) g = 1 - [(a/t)^4 / (1 + 4 (a/c))] cos phi (9)" (printed p. 9)
> "The finite-width correction, f_w, from Reference 6 was f_w = [sec((pi c / 2b) sqrt(a/t))]^(1/2) (11) for c/b < 0.5.
> (Note that for the embedded crack, t is defined as one-half of the full plate thickness.)" (printed p. 10)
> Symbols: "b width or half-width of cracked plate (see Fig. 2)", "t thickness or half-thickness of plate (see
> Fig. 2)", "S remote uniform tensile stress", "phi parametric angle of the ellipse" (printed p. 5). Fig. 2(a)
> "Embedded crack": a plate 2b wide and 2t thick with a crack 2c long and 2a deep (printed p. 37).

**My calc** - F_e / f_phi for the benchmark blocks (the eighth model's half-sizes: b along c, t along a):

| block (full size) | crack | a/c | a/t | c/b | bracket (5) | g at phi 0 | f_w | F_e / f_phi |
|---|---|---|---|---|---|---|---|---|
| 80 x 80 x 80 mm | penny a = 4 mm | 1 | 0.1 | 0.1 | 1.000474 | 0.999980 | 1.000617 | 1.00107 (phi 0) / 1.00109 (90 deg): +0.11 % |
| 160 x 80 x 80 mm | ellipse a = 4, c = 8 mm | 0.5 | 0.1 | 0.1 | 1.001128 | 0.999967 | 1.000617 | 1.00171 / 1.00175: +0.17 % |
| 48 x 48 x 48 mm (bench_fracture FR3) | penny a = 4 mm | 1 | 0.167 | 0.167 | 1.001433 | 0.999846 | 1.002865 | 1.00415 / 1.00430: +0.42 % |

So in these blocks the infinite-body solution is the reference to within 0.2 % - far inside the 3 % tolerance. (The
fit is for a plate long in the load direction; the blocks here are as long as they are wide, which the factors do
not cover - they only show that the remaining finite-size effect is a fraction of a percent.)

### B15.2 Penny-shaped crack under shear: K_II and K_III along the front (for the inclined penny crack)

Tada's handbook is paywalled; no public lecture notes with the formula were found (searched: Wikipedia - only the
tension case; Saouma's notes - only tension and Irwin's ellipse; Bower's solidmechanics.org - blocked by a bot check,
dropped; Paulino's author copy of Walters et al. 2006 - 404). The public source used is an NIH author manuscript in
PubMed Central: Lekesiz, Katsube, Rokhlin & Seghi, "The stress intensity factors for a periodic array of interacting
coplanar penny-shaped cracks", Int. J. Solids Struct. 50(1) (2013) 186-200, doi 10.1016/j.ijsolstr.2012.09.018,
https://pmc.ncbi.nlm.nih.gov/articles/PMC4862619/ (equations read from the page's MathML):
> "The mode II and III SIFs for a non-interacting crack subjected to traction t 0 in the x direction ( s 0 = 0) are
> given by K_II^0(phi) = 4 t^0 sqrt(a) / (sqrt(2) pi (2 - upsilon)) cos(phi), K_III^0(phi) = -4 t^0 sqrt(a) (1 - upsilon)
> / (sqrt(2) pi (2 - upsilon)) sin(phi). (27)"
> "where the normalization factor K_I^0 = p^0 sqrt(2a) / pi is the SIF for a crack loaded by a uniform normal pressure
> p 0"
> Figure 6 / 8 captions: "... as a function of the crack density parameter a/b and angle around the crack edge phi";
> "As a/b approaches zero, the normalized mode II SIF behaves like an isolated crack (see Eq. (27) 1 )".
(upsilon = Poisson's ratio; phi is measured round the crack edge from the x axis, the direction of the shear traction.)

The paper's SIFs are in units where a uniform pressure gives p sqrt(2a) / pi; the usual K (Wikipedia, section 4.1)
gives 2 p sqrt(a / pi) - a factor sqrt(2 pi) larger. The ratios do not depend on that (**my calc**):
K_II / K_I^0 = 2 cos(phi) / (2 - nu), K_III / K_I^0 = -2 (1 - nu) sin(phi) / (2 - nu) at t = p, so in the usual units
    K_II(phi)  = 4 t sqrt(a / pi) cos(phi) / (2 - nu),   K_III(phi) = -4 (1 - nu) t sqrt(a / pi) sin(phi) / (2 - nu)
(the familiar Kassir-Sih form). Remote uniaxial tension s at angle beta to the crack normal is resolved on the crack
plane into a normal p = s cos^2(beta) and a shear t = s sin(beta) cos(beta) along the plane's steepest-slope line -
the same resolution as Wikipedia's "slanted crack in a biaxial stress field" with alpha = 0 (section 4.1's page:
"K_I = sigma sqrt(pi a) (cos^2 beta + alpha sin^2 beta)", "K_II = sigma sqrt(pi a) (1 - alpha) sin beta cos beta").
**My calc** at beta = 45 deg, s = 100 MPa, a = 10 mm, nu = 0.3: K_I = s sqrt(a/pi) = 5.6419 MPa sqrt(m) all round;
|K_II| = 2 s sqrt(a/pi) / 1.7 cos(phi), largest 6.6375; |K_III| = 1.4 s sqrt(a/pi) / 1.7 sin(phi), largest 4.6463.
