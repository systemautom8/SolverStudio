# Verification benchmark catalog (research, source-checked)

Compiled 2026-12-10 for SolverStudio automated verification tests.

**Rules used in this file**
- Every number was read from the source URL given next to it (opened on 2026-12-10). Text in "double quotes" is quoted as the source writes it (the source's own typography, e.g. "2.0 x 105" for 2.0e5, is kept inside quotes).
- Values I computed myself are marked **derived (mine)** and are only consistency checks, never targets.
- Anything that could not be confirmed from an opened source is marked **NOT CONFIRMED**.
- "Ratio" in Ansys tables = Mechanical APDL / Target. Altair OptiStruct "normalized" columns were checked to be Target / Result (e.g. 92.7 / 63.15 = 1.468), not Result / Target.
- Status: **FULL** = definition + target + source confirmed; **PARTIAL** = something missing (listed under "Gaps").

Sources that were readable: Ansys help (ansyshelp.ansys.com/public/..., no login: MAPDL Verification Manual incl. Part III NAFEMS Benchmarks, Ansys LS-DYNA Verification Manual, Ansys Fluids Verification Manual), COMSOL Application Library documentation (doc.comsol.com HTML), Abaqus Benchmarks Guide mirrors (abaqus.uclouvain.be, ceae-server.colorado.edu incl. input files), Altair OptiStruct/SimSolid verification manuals (help.altair.com), Autodesk Fusion verification pages (help.autodesk.com). Sources that could not be read are listed in Appendix A.

## 0. Summary

| § | Problem | Key target (location) | Status | Main source |
|---|---|---|---|---|
| 1.1 | NAFEMS LE1 elliptic membrane | σyy = 92.7 MPa at D (2, 0) | FULL | COMSOL, Abaqus, Ansys, Fusion, Altair |
| 1.2 | NAFEMS LE10 thick plate | σyy = -5.38 MPa at D (2, 0, 0.6) | FULL | COMSOL, Abaqus (+ input file), Altair |
| 1.3 | NAFEMS LE11 cylinder/taper/sphere, thermal load | σzz = -105 MPa at A (1, 0, 0) | FULL | Ansys Part III (+ input), Abaqus, Altair |
| 1.4 | Ansys VM25 thick cylinder (Lamé) | σt = 50000 psi at r = a, etc. | FULL | Ansys VM25 |
| 2.1 | NAFEMS FV32 tapered membrane | f1-f6 = 44.623 ... 391.44 Hz | FULL | Abaqus (+ input file), SimSolid |
| 2.2 | NAFEMS FV52 solid square plate | f4 = 45.897 Hz ... f10 = 206.19 Hz | FULL (source conflict noted) | Ansys Benchmark C5, Altair |
| 3.1 | Euler bar, hinged ends (VM127) | Fcr = 38.553 lb | FULL | Ansys VM127, LS-DYNA VM-058 |
| 3.2 | Cantilever square column (Fusion) | Pcr = 16,867 N | FULL | Autodesk Fusion |
| 4.1 | NAFEMS T3 1-D transient | 36.60 °C at x = 0.08 m, t = 32 s | FULL | Abaqus, Altair, Wolfram |
| 4.2 | NAFEMS T4 2-D convection | 18.25 °C at E (0.6, 0.2) | FULL | COMSOL, Abaqus, Ansys C6, Altair |
| 4.3 | NAFEMS T2 1-D radiation | T_B = 927 K | FULL (no vendor numbers) | Abaqus |
| 4.4 | NAFEMS T1 hot-spot membrane | σyy = 50.0 MPa at D | PARTIAL | Abaqus, Altair |
| 4.5 | Ansys VM28 transient slab | 140.0 °C at Y = 0.9777 m, t = 2000 s, etc. | FULL | Ansys VM28 / C7 |
| 4.6 | LS-DYNA hollow sphere + convection | 36.7617 °C at r = 3.51419 m | FULL | Ansys LS-DYNA VM-001 |
| 4.7 | NAFEMS axisymmetric transient | 186.5 °C at r = 0.1, z = 0.3 m, t = 190 s | FULL | COMSOL, Wolfram |
| 5.1 | Large deflection, end moment (VM26) | tip UX -2.90, UZ -6.50 mm, θ 1.26 rad | FULL | Ansys VM26 |
| 5.2 | Plastic hinge (VM24) | rotation 0.01469 / 0.02078 rad | FULL | Ansys VM24 |
| 6.1 | NAFEMS Hertz cylinder-on-block | p_max = 3585 MPa, a = 6.21 mm | FULL | COMSOL (NAFEMS, Konter 2006) |
| 6.2 | Hertz sphere on rigid plane (VM63) | a = 1.010 mm | FULL | Ansys VM63 |
| 6.3 | Hertz two cylinders (VM191) | b = 1.20 mm, d = -0.4181 mm | FULL | Ansys VM191 |
| 6.4 | Hertz half-cylinders pressure profile (VM272) | p(0) = 9.3514 | FULL | Ansys VM272 |
| 7.1 | Taylor bar, OFHC Cu, 190 m/s | Lf/L0 = 0.638, Rf/R0 = 1.78 (experiment) | FULL target; LS-DYNA numbers not published | Ansys LS-DYNA VM-027/028 + Zerilli & Armstrong 1987 |
| 7.2 | Copper rod impact 227 m/s (Abaqus) | shortening -13.11 mm | FULL (code-to-code) | Abaqus Benchmarks 1.3.10 |
| 7.3 | Taylor test, steel (Altair) | length 14.6 mm at 176 m/s, etc. | PARTIAL | Altair OS-V 1200 |
| 7.4 | Ball on flexible surface (VM-061 / VM65) | max Z = -1.5507 in at 0.10044 s | FULL | Ansys LS-DYNA, MAPDL |
| 7.5 | Rubber sphere drop, COR | 0.5912 / 0.6399 / 0.6619 | FULL | Ansys LS-DYNA IMPACT-001 |
| 7.6 | Split-Hopkinson bar wave | 0.3035 GPa, 0.1156 ms | FULL | Ansys LS-DYNA IMPACT-004 |
| 7.7 | Drop of block on spring scale | pan Uy = -0.25 | PARTIAL (target basis unclear) | Ansys LS-DYNA WB-002 |
| 8.1 | Schäfer-Turek 2D-1, Re = 20 | cD 5.57-5.59, cL 0.0104-0.0110, La 0.0842-0.0852, ΔP 0.1172-0.1176 | FULL | Paper, FeatFlow, LS-DYNA FLUID-003 |
| 8.2 | Schäfer-Turek 2D-2 / 2D-3 / 3D-1Z | interval tables | PARTIAL | Paper, FeatFlow, LS-DYNA FLUID-004/006 |
| 8.3 | Lid-driven cavity (Ghia 1982) | Tables I-II, Re 100-10000 | FULL | Original paper scan + transcriptions |
| 8.4 | Turbulent backward-facing step (Driver & Seegmiller) | x_r/H = 6.26 ± 0.10 | FULL (target) | NASA TMR, NPARC/WIND, SimScale |
| 8.5 | Laminar pipe flow (VMFL005) | Δp = 10.24 Pa | FULL | Ansys Fluids VM |
| 9.1 | On-axis B of cylinder / block magnet | closed-form formulas | FULL (formula) | supermagnete FAQ |
| 9.2 | PM circuit with air gap (VM169) | B = 0.7387 T, H_gap = 587860 A/m | FULL | Ansys VM169 |
| 9.3 | TEAM 23 PM forces (measured) | force tables (gram-force) | PARTIAL | Compumag TEAM 23 |
| 10.1 | Quadpole wires potential (VM49) | V = 105.05 V at r = 470 mm, 0° | FULL | Ansys VM49 |
| 10.2 | Charged spheres force (VM51) | -0.1236E-10 N | PARTIAL | Ansys VM51 |
| 10.3 | Microstrip capacitance (VM120) | 178.1 pF/m | FULL (code-to-code) | Ansys VM120 |
| 10.4 | Wire resistance (COMSOL) | 0.212 mΩ | PARTIAL | COMSOL |
| 10.5 | Resistor network (VM117) | V2 = 28.0 V, V3 = 19.0 V | FULL | Ansys VM117 |
| 11.1 | Rigid room modes 5 x 4 x 2.6 m | 34.3 ... 103 Hz | FULL | COMSOL |
| 11.2 | Cavity with partition (Petyt) | 577 / 1450 / ... Hz | FULL | Abaqus Benchmarks 2.4.1 |
| 11.3 | Pulsating sphere radiation (NAFEMS) | SPL vs f at r = 1, 15 m | PARTIAL (targets derived from the analytic formula; match Ansys ratios) | Ansys VMR083-CA1 |
| 11.4 | Duct cut-on frequencies | 572.0 / 858.0 / 1031.2 / 1144.0 Hz | PARTIAL | COMSOL |

How the research was done: the structural, buckling, nonlinear and contact sections were read directly; the thermal, explicit, CFD and EM/acoustics sections were gathered by parallel research passes that quoted each page verbatim, and I re-opened a sample of their key pages to confirm the quoted values (Ansys VM28, VM169, VM-LSDYNA-SOLVE-027, FLUID-003, IMPACT-001, IMPACT-004; Abaqus T3, rod impact and acoustic cavity; COMSOL T4 and room modes; supermagnete formulas; NASA TMR; the Schäfer-Turek, Ghia and Zerilli-Armstrong PDF text layers). I recomputed T3, T4, VM49, VM169, VMR083-CA1, the room modes, the magnet formulas, the two-sphere capacitance and VM117 independently.

---

## 1. Linear static

### 1.1 NAFEMS LE1 - Elliptic membrane (plane stress) - FULL

Sources
- COMSOL 6.4, "Stress Analysis of an Elliptic Membrane": https://doc.comsol.com/6.4/doc/com.comsol.help.models.sme.elliptic_membrane/elliptic_membrane.html
- Abaqus Benchmarks Guide, LE1: https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-le1.htm
- Ansys MAPDL VM Part III, VMFEBSTA-LE1: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_vmfebstale1.html
- Autodesk Fusion "Static stress 01: elliptic membrane under uniform pressure": https://help.autodesk.com/cloudhelp/ENU/Fusion-Simulate/files/GUID-D258911F-A85E-44C3-A510-74585BA992A2.htm
- Altair OptiStruct OS-V 0010: https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_le1_r.htm
- Original: "Test LE1 from NAFEMS publication TNSB, Rev. 3, "The Standard NAFEMS Benchmarks," October 1990." (Abaqus); "G.A.O. Davies, R.T. Fenner, and R.W. Lewis, Background to Benchmarks, NAFEMS, Glasgow, 1993." (COMSOL)

Geometry (quarter model in x-y; Ansys page)
- Inner edge AD: "(x/2)2 + y2 = 1" -> ellipse, semi-axes 2.0 m (x) and 1.0 m (y)
- Outer edge BC: "(x/3.25)2 + (y/2.75)2 = 1"
- "Origin to D = 2.0m", "Length DC = 1.25m", "Origin to A = 1.0m", "Length AB = 1.75m" -> D = (2, 0), C = (3.25, 0), A = (0, 1), B = (0, 2.75) m
- "Thickness = 0.1m"; plane stress. COMSOL: the thickness "actually does not influence the analysis".
- Fusion writes the same curves in its own axes: "(Y/2)2 + Z2 = 1", "(Y/3.25)2 + (Z/2.75)2 = 1", "Thickness = 100 mm".

Material: "Linear elastic, Young's modulus = 210 GPa, Poisson's ratio = 0.3" (Abaqus; its "density = 7800 kg/m3" is only for the explicit run).

BCs and load: "ux=0 along edge AB, uy=0 along edge CD." "Uniform outward pressure of 10 MPa at outer edge BC." (Abaqus). COMSOL: "An evenly distributed load of 10 MPa acts along the outward normal of the outer boundary."

Mesh notes (COMSOL): "The 'coarse' mesh has 6 quadrilateral or 12 triangular elements." "The 'fine' mesh has 24 quadrilateral or 48 triangular elements." COMSOL notes its triangular mesh "is not identical to the one in the original benchmark".

**Target:** "Tangential edge stress (σyy) at D is 92.7 MPa" (Abaqus). COMSOL: "The target value according to Ref. 1 is 92.7 MPa"; for its convergence study COMSOL measures error against 92.65817 MPa because 92.7 has only three digits.

Vendor results for sigma_yy at D

| Code / element | Coarse | Fine |
|---|---|---|
| COMSOL quad, quadratic | 89.0 (-4.0 %) | 92.7 (0.0 %) |
| COMSOL quad, linear | 71.0 (-23.3 %) | 85.5 (-7.7 %) |
| COMSOL quad, cubic | 93.7 (+1.1 %) | 92.5 (-0.2 %) |
| COMSOL triangle, quadratic | 74.2 (-20.0 %) | 87.7 (-5.4 %) |
| COMSOL triangle, linear | 33.9 (-63.4 %) | 54.1 (-41.6 %) |
| Abaqus CPS8 | 84.54 (-9 %) | 92.81 (0.12 %) |
| Abaqus CPS8R | 85.80 (-7 %) | 90.07 (-3 %) |
| Abaqus CPS6 | 89.10 (-4 %) | 94.01 (1 %) |
| Abaqus CPS4 | 66.73 (-28 %) | 84.54 (-9 %) |
| Abaqus CPS4R | 40.48 (-56 %) | 56.18 (-39 %) |
| Abaqus CPS3 | 51.04 (-45 %) | 71.26 (-23 %) |
| Altair Quad8 shell | 86.67 | 91.48 |
| Altair Hex20 | 87.46 | 91.01 |
| Altair Tetra10 | 95.96 | 95.28 |
| Ansys SHELL181 (page labels it "SYY at C") | - | 93.026, ratio 1.004 |
| Autodesk Fusion (parabolic tets, 150 mm) | - | 92.83 (0.14 %) |

Test note: the stress is a peak at the hole edge; linear and reduced-integration elements under-predict strongly on NAFEMS meshes (see table), so compare a converged quadratic result.

### 1.2 NAFEMS LE10 - Thick plate under pressure (3D) - FULL

Sources
- COMSOL 6.4, "thick plate": https://doc.comsol.com/6.4/doc/com.comsol.help.models.sme.thick_plate/thick_plate.html
- Abaqus Benchmarks Guide, LE10: https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-le10.htm ; input file (coarse C3D20): https://ceae-server.colorado.edu/v2016/books/eif/nle10fkc.inp
- Altair OptiStruct OS-V 0060: https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_le10_r.htm
- Original: "Test LE10 from NAFEMS Publication TNSB, Rev. 3" (Abaqus); COMSOL cites Background to Benchmarks 1993, "page 77, Test No LE10, "Thick Plate Pressure"".

Geometry
- Plan form as LE1: outer ellipse a-semiaxis 3.25 m, b-semiaxis 2.75 m (COMSOL, 90 deg sector). Hole: Abaqus input nodes on the hole edge run from "1, 0.00000E+00, 1.0000" to "13, 2.0000, 0.00000E+00" (e.g. "2, 0.29000, 0.98943") -> ellipse semi-axes 2.0 m and 1.0 m (checked: (0.29/2)^2 + 0.98943^2 = 1.000, derived (mine)).
- Thickness 0.6 m: COMSOL extrudes to 0.3 m and 0.6 m (two layers), plate spans z = 0 to 0.6 m.
- Point D: COMSOL "on the top surface at the inside of the hole, coordinate (2, 0, 0.6) m".

Material: "Isotropic with E = 210 GPa, ν = 0.3." (COMSOL); Abaqus input "*ELASTIC 210.E9,0.3".

BCs (Abaqus page): "uy = 0 on face DCD′C′. ux = 0 on face ABA′B′." "ux = uy = 0 on face BCB′C′. uz = 0 on line EE′" "(E is the midpoint of edge CC′; E′ is the midpoint of edge BB′)." i.e. symmetry on x = 0 and y = 0, outer curved face fixed in x and y, outer face mid-thickness line fixed in z.

Load: "Uniform normal pressure of 1.0 MPa on the upper surface of the plate." (Abaqus); COMSOL "A distributed load of 1 MPa on the upper surface pointing in the negative z direction."

Mesh notes (COMSOL): extra lines reproduce the original benchmark mesh; mapped mesh with 2 elements on loaded boundaries, then swept. COMSOL warns the mid-plane edge constraint is singular and gives mesh-dependent local stresses that do not affect results far away.

**Target:** sigma_yy at D = **-5.38 MPa** (COMSOL: NAFEMS reference value "-5.38 MPa"; Abaqus mirror renders "Direct stress, σyy = 5.38 MPa at point D" with the sign lost in an image, while all its results are negative; Altair normalizes to "5.38 MPa").

Vendor results for sigma_yy at D (MPa)

| Code / element | Coarse | Fine |
|---|---|---|
| COMSOL 6.4 (benchmark-like mesh) | -5.72 ("about 6%") | - |
| Abaqus C3D20 | -6.72 (+25.00 %) | -5.64 (+4.83 %) |
| Abaqus C3D20R | -7.93 (+47.39 %) | -5.53 (+2.78 %) |
| Abaqus C3D10 | -5.44 (+1.15 %) | -5.77 (+7.24 %) |
| Abaqus C3D10HS | -5.08 (-3.72 %) | -5.51 (+2.42 %) |
| Abaqus C3D10M | -5.57 (+3.53 %) | -5.89 (+9.48 %) |
| Altair Hex20 (unsigned on page) | 5.32 | 5.58 |
| Altair Tetra10 (unsigned on page) | 5.741 | 5.029 |

Note: a web-search summary attributed -5.57 MPa to an older COMSOL version; only the 6.4 value (-5.72) was read directly.

### 1.3 NAFEMS LE11 - Solid cylinder/taper/sphere under temperature load - FULL (geometry from Ansys input keypoints)

Sources
- Ansys MAPDL VM Part III, VMLSB2-LE11: https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/ans_vm/vmlsb2le11.html ; input listing: https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/ans_vm/vmlsb2le11185txt.html
- Abaqus Benchmarks Guide, LE11: https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-le11.htm
- Altair OptiStruct OS-V 0070: https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_le11_r.htm
- Original: "Test LE11 from NAFEMS Publication TNSB, Rev. 3" (Abaqus); Ansys cites NAFEMS report LSB2 (1990), test LE11.

Geometry: axisymmetric thick-walled body (cylinder + taper + spherical cap), one quarter modelled. Ansys input keypoints (x = radius, z = axis; Ansys z points opposite to the NAFEMS z, see temperature note): "K,1,1.39,0,0", "K,2,1.21,0,-0.707", "K,3,0,0,0", "K,4,1,0,0", "K,5,1,0,-1.39", "K,6,1,0,-1.79", "K,7,0.70710,0,-1.79", "K,8,0.70710,0,-0.70710"; arcs "LARC,4,8,3,1" (radius 1 about the origin) and "LARC,1,2,3,1.4" (radius 1.4). Profile revolved 90 deg about the z-axis. Ansys page also states "Thickness = 0.01 m" (meaning unclear for a solid; NOT CONFIRMED what it refers to). Units m.

Material: "E = 210E+03 MPa", "ν = 0.3", thermal expansion "2.3e-04 /°C" (Ansys); Abaqus: "coefficient of thermal expansion = 2.3E−4/°C".

Load: temperature field "T °C = (x2 + y2) ½ + z" (Ansys page; Altair writes "(x2 + y2)1/2 + z"), i.e. T = sqrt(x^2 + y^2) + z. The Ansys input applies T = sqrt(X^2+Y^2) - Z(Ansys), consistent with the flipped axis. Reference (stress-free) temperature 0 °C is implied (NOT CONFIRMED in text). Note: the Abaqus mirror text renders the field without the square root; the Ansys and Altair pages both show the 1/2 power.

BCs: "uy= 0 on the plane y= 0. ux= 0 on the plane x= 0. uz= 0 on the plane z= 0 and the face HIH′I′." (Abaqus). Ansys: "Symmetry on XZ plane: Uy = 0", "Symmetry on YZ plane: Ux = 0", "Symmetry on XY plane: Uz = 0", "Face HIH'I': Uz = 0".

**Target:** "Direct stress, σzz = −105 MPa at point A" (Abaqus). Ansys reads SZZ at node (1,0,0) ("N1 = NODE(1,0,0)") and compares with "*VFILL,VALUE(1,1),DATA,-105" -> point A = (1, 0, 0) m.

Vendor results (sigma_zz at A, MPa)

| Code / element | Coarse | Fine |
|---|---|---|
| Ansys SOLID185 | - | -102.082 (ratio 0.972) |
| Ansys SOLID186 | - | -103.268 (ratio 0.984) |
| Abaqus C3D20 | -96.71 (-7.9 %) | -103.26 (-1.7 %) |
| Abaqus C3D20R | -93.04 (-11.4 %) | -99.60 (-5.1 %) |
| Altair Hex20 | -93.21 | -99.12 |
| Altair Penta15 | -100.3 | -103.7 |
| Altair Tetra10 | -91.97 | -98.68 |

Gaps: the NAFEMS figure (letters H, I, A in context) was not readable; the geometry above is the Ansys input-file geometry, which reproduces the target within 1.6-2.8 %.

### 1.4 Ansys VM25 - Thick-walled cylinder (Lamé) under internal pressure, then rotation - FULL

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM25.html ("VM25: Stresses in a Long Cylinder"; reference Timoshenko, Strength of Material Part II, 3rd ed. 1956, p. 213, problem 1, art. 42)

Definition: inner radius a = 4 in, outer radius b = 8 in, "Xi = 5.43 in" (radius of the rotation result point); E = 30 x 10^6 psi, ν = 0.3, ρ = 0.00073 lb-sec²/in⁴. Load case 1: internal pressure p = 30,000 psi. Load case 2: unpressurized, ω = 1000 rad/sec about the axis. PLANE183 axisymmetric; "The axial length is arbitrarily selected."

**Targets vs Ansys**

| Case | Quantity | Location | Target | Mechanical APDL | Ratio |
|---|---|---|---|---|---|
| p = 30,000 psi | radial displacement, in | r = 4 in | 0.0078666 | 0.0078667 | 1.000 |
| | σr, psi | r = 4 | -30000 | -29908.05 | 0.997 |
| | σr, psi | r = 6 | -7778 | -7757.54 | 0.997 |
| | σr, psi | r = 8 | 0 | 6.734 | - |
| | σt, psi | r = 4 | 50000 | 49908.05 | 0.998 |
| | σt, psi | r = 6 | 27778 | 27757.54 | 0.999 |
| | σt, psi | r = 8 | 20000 | 19993.27 | 1.000 |
| ω = 1000 rad/s | σr, psi | r = 4 | 0.0 | 49.307 | - |
| | σt, psi | r = 4 | 40588 | 40526.29 | 0.998 |
| | σr, psi | r = 5.43 | 4753 | 4745.72 | 0.998 |
| | σt, psi | r = 5.43 | 29436 | 29406.57 | 0.999 |

Check, derived (mine): Lamé σt(a) = p(b²+a²)/(b²−a²) = 30000·80/48 = 50000 psi; u(a) = (a p/E)[(a²+b²)/(b²−a²) + ν] = 0.004·1.96667 = 0.0078667 in (open-end / zero axial stress form), matching the targets.

---

## 2. Free vibration

### 2.1 NAFEMS FV32 - Cantilevered tapered membrane - FULL

Sources
- Abaqus Benchmarks Guide, FV32: https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-fv32.htm ; input file (CPS8): https://ceae-server.colorado.edu/v2016/books/eif/nfv32f8c.inp
- Altair OptiStruct OS-V 0440: https://help.altair.com/hwsolvers/os/topics/solvers/os/cantilevered_tapered_membrane_fv32_r.htm
- Altair SimSolid SS-V 2100: https://help.altair.com/ss/en_us/topics/simsolid/verification%20manual/modal_analysis_test_problem_vm11_r.htm
- Original: "Test FV32 from NAFEMS publication TNSB, Rev. 3, "The Standard NAFEMS Benchmarks," October 1990."

Geometry (Abaqus input nodes): "1,0.,-2.5", "17,10.,-.5", "801,0.,2.5", "817,10.,.5" -> trapezoid in x-y, length 10 m, root edge x = 0 from y = -2.5 to 2.5 m (5 m), tip edge x = 10 m from y = -0.5 to 0.5 m (1 m), symmetric about the x-axis. "Plate thickness = 0.05 m." Plane stress membrane.

Material: "Young's modulus = 200 GPa, Poisson's ratio = 0.3, density = 8000 kg/m3."

BCs: "ux=uy=0 along the y-axis. uz=0 at all nodes." (root edge clamped in-plane; in-plane modes only).

**Target frequencies (Hz)** (Abaqus "NAFEMS" row; SimSolid lists the same values with unit Hz)

| Mode | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| NAFEMS | 44.623 | 130.03 | 162.70 | 246.05 | 379.90 | 391.44 |
| Abaqus CPS8 | 44.636 (0.04 %) | 130.14 (0.08) | 162.72 (0.01) | 246.63 (0.24) | 382.02 (0.56) | 391.55 (0.03) |
| Abaqus CPS6 | 44.624 (0.00) | 130.04 (0.00) | 162.70 (0.00) | 246.09 (0.02) | 379.99 (0.02) | 391.45 (0.02) |
| Abaqus CPS4 | 44.782 (0.36) | 130.63 (0.46) | 162.59 (-0.07) | 246.79 (0.30) | 379.14 (-0.20) | 389.83 (-0.41) |
| Abaqus CPS4I | 44.524 (-0.23) | 129.55 (-0.09) | 162.55 (-0.09) | 244.13 (-0.78) | 374.46 (-1.43) | 389.60 (-0.47) |
| SimSolid | 44.604 | 129.96 | 162.63 | 245.86 | 379.48 | 391.28 |

Conflict to be aware of: the current Altair OptiStruct page lists a different "closed-form f*" set (44.61, 131.120, 162.813, 250.666, 392.555, 393.157 Hz) with normalized values 1.001-1.033 for a 16x8 CQUAD4 mesh. Use the NAFEMS row above.

### 2.2 NAFEMS FV52 - Simply-supported "solid" square plate (3D) - FULL (with a source conflict noted)

Sources
- Ansys MAPDL VM "Benchmark C5: Simply-Supported Solid Square Plate": https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VMC5.html (reference: NAFEMS "The Standard NAFEMS Benchmarks", Rev. TSNB, Aug 1989, "Test No. FV52 (modified)")
- Ansys MAPDL VM Part III, VMP09-T52: https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/ans_vm/vmp09t52.html
- Altair OptiStruct OS-V 0455: https://help.altair.com/hwsolvers/os/topics/solvers/os/simply_supported_soid_square_plate_fv52_r.htm
- Abaqus Benchmarks Guide, FV52: https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-fv52.htm

Definition: square plate a = 10.0 m, thickness t = 1.0 m (Ansys C5: "a = 10.0 m and t = 1.0 m"); E = 200 x 10^9 N/m², ν = 0.3, ρ = 8000 kg/m³. Support: uz = 0 along the four edges of the bottom face only (Ansys C5: "At Z = 0 UZ = 0 along 4 edges", "support is on the bottom plate edges only"; Abaqus: "uz=0 along all four edges on the plane z =−0.5" for a mid-plane origin). No in-plane restraint: modes 1-3 are rigid-body (Ansys: "Three rigid body modes are correctly predicted in every test case analyzed").

**Target frequencies (Hz)** (Ansys C5 "Target"; Altair "closed-form" identical)

| Mode | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|
| Target | 45.897 | 109.44 | 109.44 | 167.89 | 193.59 | 206.19 | 206.19 |
| Ansys SOLID185 (8x8x3) ratio | 0.987 | 1.041 | 1.041 | 1.032 | 1.016 | 1.016 | 1.016 |
| Ansys SOLID187 ratio | 0.970 | 0.992 | 0.992 | 0.988 | 1.000 | 1.000 | 1.000 |
| Altair HEXA20 (4x4x1), normalized | 0.9760 | 1.0101 | 1.0101 | 1.0072 | 1.0017 | 1.0022 | 1.0022 |
| Altair HEXA8 (8x8x3), normalized | 0.9874 | 1.0413 | 1.0413 | 1.0322 | 1.0164 | 1.0164 | 1.0164 |
| Ansys VMP09-T52 SOLID186 (Hz) | 43.837 | 106.751 | 106.751 | 161.176 | 193.796 | 205.971 | 205.971 |

Conflicts: (1) the Abaqus FV52 page's "NAFEMS" row reads 44.092, 106.66, 106.66, 156.23, 193.58, 200.13, 200.13 (identical to its C3D8I row), which does not match Ansys/Altair; (2) older Altair pages reportedly gave 265.81 Hz for mode 7 (search summary only, not opened). The Ansys C5 targets above are the ones printed as "Target Frequency (Hz)".

---

## 3. Buckling

### 3.1 Ansys VM127 / LS-DYNA VM-058 - Euler bar with hinged ends - FULL

Sources
- https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM127.html ("Buckling of a Bar with Hinged Ends (Line Elements)")
- https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-solve-058.html
- Reference: Timoshenko, Strength of Material Part II, 3rd ed., 1956, p. 148, art. 29.

Definition: length 200 in; "square cross-section with width and height set to 0.5 inches"; E = 30 x 10^6 psi; F = 1 lb applied axial load (eigenvalue = critical load). Ansys models the upper half: "The boundary conditions become free-fixed for the half symmetry model." BEAM188.

**Target:** Fcr = **38.553 lb**. Ansys (PSTRES and linear perturbation): 38.553, ratio 1.000. LS-DYNA implicit eigen-buckling: target "38.5531", LS-DYNA "38.7117", error "0.41%".
Check, derived (mine): π²EI/L² with I = 0.5⁴/12 = 0.0052083 in⁴ gives 38.553 lb.

### 3.2 Autodesk Fusion "Structural buckling 01: square column" (SI, cantilever) - FULL

Source: https://help.autodesk.com/cloudhelp/ENU/Fusion-Simulate/files/GUID-B3839814-8098-42E5-90C4-C139252107EE.htm (reference Timoshenko & Gere, Theory of Elastic Stability, 3rd ed., 1970)

Definition: "Cross Section = 25 mm x 25 mm", "Length = 1 m", "Modulus of Elasticity = 2.1 x 105 MPa", "Poisson's Ratio = 0.3", "Fully Fixed (X, Y, and Z) at the bottom (–Z end)", "1 N Force at the top (+Z end)". Mesh: parabolic tets, 8 mm.

**Target:** critical load mode 1 = **16,867 N** (labelled "NAFEMS" on the page); Fusion 16,881 N, "0.083 %".
Check, derived (mine): π²EI/(4L²) = π²·210000·(25⁴/12)/(4·1000²) = 16,867 N.

---

## 4. Thermal

NAFEMS thermal set: the NAFEMS resource page lists the thermal tests as "T1 Membrane with hotspot", "T2 One dimensional heat transfer with radiation", "T3 One-dimensional transient heat transfer", "T4 Two-dimensional heat transfer with convection" (https://www.nafems.org/publications/resource_center/r0006/). There is no T5 (Abaqus simabmk-c-t5.htm returns 404). NAFEMS notes that "one of the benchmarks (test T3 for transient thermal analysis) proved unsatisfactory" and "Revision 2 has corrections to LE8, LE10, LE11 and T3" (https://nafems.org/publications/resource_center/p18); the 36.60 °C target below is the TNSB Rev. 3 value.

### 4.1 NAFEMS T3 - One-dimensional transient heat transfer - FULL

Sources
- Abaqus Benchmarks Guide T3: https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-t3.htm (figure bmkt3.png in https://abaqus.uclouvain.be/English/SIMA3DXRefImages/)
- Altair OptiStruct T3: https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_t3_r.htm
- Wolfram PDEModels heat-transfer verification tests: https://reference.wolfram.com/language/PDEModels/tutorial/HeatTransfer/HeatTransferVerificationTests.html
- Original: "Test T3 from NAFEMS publication TNSB, Rev. 3, "The Standard NAFEMS Benchmarks," October 1990."

Definition: bar A-B of length 0.1 m (figure label "0.1"; Wolfram "Line[{{0}, {0.1}}]"); "The thickness and width of the bar are each 0.01 m." "Conductivity = 35.0 W/m°C, specific heat = 440.5 J/kg°C, density = 7200 kg/m3." "Temperature prescribed as 0°C at end A, and as 100 sin(πt/40)°C at end B, where t is time in seconds." "No heat flux perpendicular to AB." Initial "All temperatures = 0°C." "The total simulation time is 32 seconds." Mesh: Abaqus "A uniform mesh with 5 elements along the length of the bar is used."; Altair 5 (coarse) and 10 (fine) elements. Time step: not stated in any source.

**Target:** "Temperature of 36.60°C at x = 0.08 m at 32 secs." (x measured from end A, i.e. 0.02 m from the driven end B). Wolfram mirrors the bar (sinusoid at x = 0, evaluates x = 0.02) with "TRef = 36.6" and asserts "RelError < 10 ^ -3". Check, derived (mine): Crank-Nicolson, 1001 nodes, Δt = 5 ms gives 36.603 °C.

Vendor results (°C, coarse / fine, % as printed)
- Abaqus linear elements (DC1D2, DC2D4, CPS4RT, ...): 34.54 (-5.6 %) / 35.51 (-3.0 %); DC1D3 and DC2D8: 35.88 (-2.0 %) / 36.09 (-1.4 %); DC2D6: 36.27 (-0.9 %) / 36.14 (-1.3 %); DS3: 34.54 / 36.20 (-1.1 %); CPE6MT 35.81 (-2.2 %) / 36.0 (-1.6 %)
- Abaqus/Explicit CPS4RT 35.09 (-4.1 %) / 36.27 (-0.9 %); CAX3T 34.98 (-4.4 %) / 36.08 (-1.4 %)
- Altair CBEAM/Quad4: 33.6 / 34.58; Quad8: 35.1 / 35.19 (normalized = target/result, e.g. "1.089285714")

Test note: the result depends on the time step as much as on the mesh; vendors do not state their Δt, so use a converged Δt and mesh for a tight check against 36.60.

### 4.2 NAFEMS T4 - Two-dimensional steady heat transfer with convection - FULL

Sources
- COMSOL 6.4 "heat_convection_2d": https://doc.comsol.com/6.4/doc/com.comsol.help.models.mph.heat_convection_2d/heat_convection_2d.html (reference Cameron, Casey, Simpson, NAFEMS Benchmark Tests for Thermal Analysis (Summary), NAFEMS 1986)
- Abaqus Benchmarks Guide T4: https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-t4.htm
- Ansys MAPDL VM "Benchmark C6" ("Test No. T4 (modified)"): https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VMC6.html (listing Hlp_V_VMBC6TXT.html)
- Altair OptiStruct T4: https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_t4_r.htm
- Wolfram (as 4.1)

Definition: rectangle A(0,0), B(0.6,0), C(0.6,1.0), D(0,1.0) m (COMSOL: "0.6 m-by-1.0 m domain"; Abaqus figure labels 0.6, 1.0). k: "The thermal conductivity is 52 W/(m·°C)." BCs: "The lower boundary is kept at 100°C." "The left boundary is insulated." "The upper and right boundaries are convecting to 0°C with a heat transfer coefficient of 750 W/(m2·°C)." Steady state, no heat generation. Abaqus 3D variants use thickness 1.0.

**Target:** temperature at E = (0.6, 0.2) m: COMSOL "The benchmark result for the target location (x = 0.6 m and y = 0.2 m) is a temperature of 18.25°C."; Wolfram "TRef = 18.25" with |rel. error| < 1e-3; Abaqus "Target solution: Temperature of 18.3°C at point E."; Ansys listing divides by 18.3; Altair "18.30 °C". Use 18.25 (18.3 is the rounded value). Check, derived (mine): second-order finite-volume grids of 10 / 5 / 2.5 mm give 18.2572 / 18.2546 / 18.2540 °C.

Vendor results (°C)

| Code / element | Coarse | Fine |
|---|---|---|
| COMSOL, 9 x 15 mapped quadratic | 18.265 | - |
| Abaqus DC2D4 | 19.34 (5.7 %) | 18.91 (3.3 %) |
| Abaqus DC2D3 | 22.40 (22.4 %) | 19.22 (5.0 %) |
| Abaqus DC2D8 | 17.90 (-2.2 %) | - |
| Abaqus DC2D6 | 17.99 (-1.7 %) | - |
| Ansys PLANE55 quad, N1 = .2 (NAFEMS mesh) / .1 | 19.3 (1.06) | 18.9 (1.03) |
| Ansys PLANE77 quad, N1 = .2 (NAFEMS mesh) / .1 | 16.4 (0.90) | 18.7 (1.02) |
| Ansys PLANE35/77 triangles, N1 = .2 / .1 | 17.9 (0.98) | 18.3 (1.00) |
| Altair 10x6 mesh: Quad4 / Quad8 / Tria3 / Tria6 | 17.77 / 17.1 / 17.29 / 16.83 | - |

Notes: Ansys ratios are relative to 18.3. The Abaqus page prints CPE6MT/CPS6MT 17.22 °C as "(5.8%)" (sign appears wrong). The Altair T4 results header copies the T3 text. In the current Ansys manual (v261) VM193 is an XFEM crack problem, not this benchmark; the old thermal VM193 could not be opened (NOT CONFIRMED).

### 4.3 NAFEMS T2 - One-dimensional heat transfer with radiation (steady) - FULL (no vendor numbers)

Source: https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-t2.htm (figure bmkt2.png)

Definition: bar A-B, length 0.1 m (figure label), cross-section 0.01 x 0.01 m; "Conductivity = 55.6 W/m°C, specific heat = 460.0 J/kg°C, density = 7850 kg/m3." (ρ, c irrelevant for steady state); "Prescribed temperature of 1000 K at end A."; "Radiation to ambient temperature of 300 K at end B." with "emissivity = 0.98, Stefan-Boltzmann constant = 5.67 × 10−8" (units printed oddly on the page). Mesh "A uniform mesh with 10 elements along the length of the bar is used."

**Target:** "Temperature at B=927 K (653.85°C)". Abaqus: "All elements yield the exact solution." (no numbers). Check, derived (thermal research pass): 927.008 K.

### 4.4 NAFEMS T1 - Membrane with hot-spot (thermal stress) - PARTIAL

Sources: https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-t1.htm (figure bmkt1-nls.png); https://help.altair.com/hwsolvers/os/topics/solvers/os/nafems_test_problem_t1_r.htm

Definition: square plate 20.0 x 20.0 mm, thickness 1.0 mm (figure labels), quarter model; "Linear elastic, Young's modulus = 100 GPa, Poisson's ratio = 0.3."; "Within the hot-spot, thermal strain (α⁢T) = 1.0 × 10−3." (zero outside).

**Target:** "σy⁢y at point D (outside the hot-spot) = 50.0 MPa." Abaqus: CPS3 54.25 (8.4 %), CPS4 50.94 (1.9 %), CPS4I 46.29 (-7.4 %), CPS4R 23.65 (-52.7 %), CPS6 54.46 (8.9 %), CPS6M 54.25 (8.5 %), CPS8 51.53 (3.1 %), CPS8R 44.06 (-11.9 %). Altair Quad4 47.26.

Gaps: hot-spot size and the exact position of D are only in the figure ("2.0 mm" label near D, meaning unclear): NOT CONFIRMED. Do not build a test until the figure geometry is confirmed.

### 4.5 Ansys VM28 - Transient heat transfer in a semi-infinite slab (convective shock) - FULL

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM28.html (listing Hlp_V_VM28TXT.html; reference Holman, Heat Transfer, 4th ed., 1976, p. 106)

Definition: "Determine the temperature distribution through the solid after 2000 seconds." Model length a = 1 m (long enough that the far end does not change), width b = 0.1 m; k = 54 W/m°C, ρ = 7833 kg/m³, c = 465 J/kg-°C; initial To = 0 °C; surface suddenly exposed to Te = 1000 °C with h = 50 W/m²-°C (listing "SF,ALL,CONV,50,1000"). Mesh: 11 PLANE77 elements biased 1:10 toward the surface ("FILL,,,,,,,,.1"); "DELTIM,10", automatic time stepping, "TIME,2000.0". Surface at Y = 1.

**Targets vs Ansys (°C)**

| Y (m) | Target | Mechanical APDL | Ratio |
|---|---|---|---|
| 0.9777 (node 11) | 140.0 | 140.2 | 1.002 |
| 0.9141 (node 9) | 98.9 | 98.7 | 0.998 |
| 0.8134 (node 7) | 51.8 | 51.6 | 0.997 |
| 0.6538 (node 5) | 14.5 | 14.4 | 0.992 |

Closed-form semi-infinite-solid-with-convection values at depth 1 − Y (derived, thermal research pass): 140.42, 98.85, 51.76, 14.45 °C; surface 157.24 °C. Ansys Benchmark C7 (https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VMC7.html) is the same Holman case scaled (c = 0.465 J/kg-°C, t = 2 s) with "Target Solution: T = 157.25" at the surface; PLANE55 155.655 (.990), PLANE77 156.523 (.995), PLANE35 156.524 (.995) with N = 16, Δt = .0667.

### 4.6 Ansys LS-DYNA VM-LSDYNA-SOLVE-001 - Hollow sphere, steady conduction with outer convection - FULL

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-solve-001.html

Definition: "ra = 2 m", "rb = 5.02839 m", "k = 1 W/(m°C)", "h = 1 W/(m2°C)"; inner surface "has an inner surface temp of 100°C"; "The external ambient temperature T∞ is 0°C"; one-eighth symmetry.

**Target:** "Compute the Steady state temperature at rc = 3.51419 m." - "the analytical solution to Tc is 36.7617°C." LS-DYNA: hex 36.9823 (0.6 %), tet4 36.9371 (0.48 %), tet10 36.3149 (-1.2 %). Check, derived (mine): series resistance (1/ra − 1/rc)/(1/ra − 1/rb + 1/(h·rb²)) gives 36.762 °C.

### 4.7 NAFEMS axisymmetric transient (cylinder heated on its surface) - FULL (COMSOL value qualitative)

Sources: COMSOL 6.4 https://doc.comsol.com/6.4/doc/com.comsol.help.models.mph.heat_transient_axi/heat_transient_axi.html ; Wolfram (as 4.1)

Definition: "This example considers the 0.3 m-by- 0.4 m domain." (r = 0-0.3 m, z = 0-0.4 m, axis on the left edge); initial 0 °C; "The other boundaries have a temperature of 1000°C."; k = 52 W/(m·°C), ρ = 7850 kg/m³, c = 460 J/(kg·°C).

**Target:** "The benchmark result for the target location (t = 190 s, r = 0.1 m and z = 0.3 m) is a temperature of 186.5°C." (Wolfram "TRef = 186.5"). COMSOL reports only "close to 186.5°C" (exact COMSOL value NOT CONFIRMED). Product-solution check (derived, thermal research pass): 186.49 °C.

### 4.8 Also found (brief)
- COMSOL "cylinder_conduction" (NAFEMS axisymmetric steady with heat flux): r = 0.02-0.10 m, height 0.14 m, k = 52, q = 5e5 W/m² on "Boundary 3", 273.15 K on "Boundaries 2, 5, and 6"; target "59.82°C (332.97 K)" at r = 0.04, z = 0.04; COMSOL 332.96 K. Which physical edges the boundary numbers are: NOT CONFIRMED. https://doc.comsol.com/6.4/doc/com.comsol.help.models.heat.cylinder_conduction/cylinder_conduction.html
- Autodesk Fusion "Thermal 01" (NAFEMS BMTTA No. 15(i)): target 213.6 °C at (0, 0, 100) mm, Fusion 213.4 °C (-0.09 %); flux-zone placement NOT CONFIRMED. https://help.autodesk.com/cloudhelp/ENU/Fusion-Simulate/files/GUID-8022B531-3307-40DB-B2D9-9AEAA62B0CB2.htm
- Ansys VM111 (cooling of a sphere): target 28.0 °F is "Based on graphical estimates" (Ansys 28.96, 1.034); not recommended.

---

## 5. Nonlinear (geometric and material)

### 5.1 Ansys VM26 - Large deflection of a cantilever under a pure end moment - FULL

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM26.html (reference: Bathe & Dvorkin, IJNME 22(3), 1986, p. 720)

Definition: plate cantilever, length 12 mm, "Width b = 1 mm", "Thickness t = 1 mm"; E = 1800 N/mm², ν = 0.0; end moment M = 15.708 N-mm (free-end nodes coupled in y-rotation); NLGEOM on, load "applied in two equal increments"; SHELL181 and SHELL281.

**Targets** ("Values are to the accuracy of graphical readout from the reference")

| Element | Quantity | Target | Mechanical APDL | Ratio |
|---|---|---|---|---|
| SHELL181 | UX free end (mm) | -2.90 | -2.77 | 0.95 |
| SHELL181 | UZ free end (mm) | -6.50 | -6.71 | 1.03 |
| SHELL181 | ROTY free end (rad) | 1.26 | 1.26 | 1.00 |
| SHELL181 | Stress x at fixed end (N/mm²) | 94.25 | 94.25 | 1.00 |
| SHELL281 | UX / UZ / ROTY / stress | -2.90 / -6.50 / 1.26 / 94.25 | -2.91 / -6.60 / 1.26 / 94.28 | 1.01 / 1.02 / 1.00 / 1.00 |

Exact check, derived (mine): EI = 1800·(1·1³/12) = 150 N·mm²; a pure moment bends the beam into a circular arc of radius R = EI/M = 9.549 mm; tip rotation θ = ML/EI = 1.2566 rad; tip UX = R·sinθ − L = −2.918 mm; |UZ| = R(1 − cosθ) = 6.598 mm; σx = M(t/2)/I = 94.25 N/mm². For an automated test the closed-form values are tighter than the graphical-readout targets.

### 5.2 Ansys VM24 - Plastic hinge in a rectangular beam (elastic-perfectly-plastic) - FULL

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM24.html (reference Timoshenko, Strength of Material Part II, 1956, art. 64, p. 349)

Definition: rectangular beam b = 1 in, h = 2 in, L = 10 in ("An arbitrary beam length is chosen"), Iz = 0.6667 in⁴; E = 30 x 10^6 psi, ν = 0.3, σyp = 36000 psi, bilinear kinematic hardening used to represent perfect plasticity; pure bending M = 1.0 to 1.5 Myp with "Myp = 24000 in-lb"; half model by symmetry; six cells through the thickness; four load increments.

**Targets (rotation, rad)**

| M/Myp | Target | Mechanical APDL | Ratio |
|---|---|---|---|
| 1.0 | 0.01200 | 0.01200 | 1.000 |
| 1.1666 | 0.01469 | 0.01459 | 0.993 |
| 1.3333 | 0.02078 | 0.02027 | 0.975 |
| 1.5 | ∞ | 0.11850 | NA |

Check, derived (mine): θ = (ML/EI)·1/sqrt(3 − 2M/Myp) with ML/EI = 0.012 at Myp reproduces 0.01469 and 0.02078.

### 5.3 Flagged, not recommended as targets
- Ansys LS-DYNA VM-LSDYNA-BENCHMARK-002 "Elastic Beam, Nonlinear Deflection under Cantilever Load" (https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-benchmark-002.html): L = 50 in, B = H = 1 in, E = 3x10^7 psi, ν = 0.3, P = 2000 lbf (modeling notes say "2000 N"); targets X = -9.4257, Y = -26.382 (LS-DYNA -9.420 / -26.376). My elastica check (derived, mine) for PL²/EI = 2.0 gives a tip deflection of 24.67 in and shortening of 8.03 in, so the published target does not follow from the published inputs. Not used.
- VM-LSDYNA-BENCHMARK-003 "Elasto-Plastic Beam ... under Cantilever Load" (https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-benchmark-003.html): L = 50 mm, b = 3 mm, h = 5 mm, E = 200 GPa, σ0 = 1300 MPa, end moment 22,000 N·mm (Tayyar 2016). Text gives l = 49.52 mm and δ = 5.982 mm while the table gives -0.4769 and -5.967 (no units). Inconsistent; not used.
- Ansys VM38 (thick cylinder) in the 2026 R1 manual now only tabulates the fully elastic case at p = 12,990 psi (σr/σt at r = 4.4 and 7.6 in); the page says the Tresca-based plastic theory should not be compared directly with von Mises results.
- Ansys Part III also contains NAFEMS geometric-nonlinear cases (VMR029-T1 Z-shaped cantilever, L = 180, H = 30, W = 20, t = 1.7, E = 2.0e5, ν = 0.3, end load 4000; https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/ans_vm/vmr029t1.html) but the page shows only Ansys values (~143) and ratios, not the NAFEMS target value (NOT CONFIRMED).

---

## 6. Contact

### 6.1 NAFEMS cylinder-on-block (Hertz line contact), COMSOL "Cylinder Roller Contact" - FULL

Sources
- COMSOL 6.4: https://doc.comsol.com/6.4/doc/com.comsol.help.models.sme.cylinder_roller_contact/cylinder_roller_contact.html (parameters come from a file there)
- COMSOL 3.5a version of the same model (parameter table printed): https://ws-bos.comsol.com/forum/thread/attachment/18824/cylinder_roller_contact_sbs-2477.pdf
- Reference: "A.W.A. Konter, Advanced Finite Element Contact Benchmarks, NAFEMS, 2006." (frictionless part only)

Definition (3.5a parameter table, 2D plane strain, half model about the vertical symmetry axis): cylinder (steel) "E2 210e3[MPa] Cylinder Young's modulus"; block (aluminium) "E1 70e3[MPa] Block Young's modulus"; "nu 0.3"; load "Fn 35[kN]" with thickness "th 1[mm]" (6.4 text: "a point load along its top with an intensity of 35 kN/mm"); cylinder radius "R 50[mm]" (circle "Radius to 50", centre (0, 50)); block drawn 200 x 200 mm (with a 100 x 300 mm cut-out rectangle used for mesh partitioning). Analytical: E_star = "2*E1*E2/((E1+E2)*(1-nu^2))", a = "sqrt(8*Fn*R/(pi*E_star*th))", p_analytical = "pmax*sqrt(1-(x/a)^2)". Mesh hint in 3.5a: element size 0.59 mm on the cylinder and 1.5 mm on the block; "at least 10 contacting nodes".

**Target:** "a contact length of 6.21 mm and a maximum contact pressure of 3585 MPa" (6.21 mm is the half-width a). COMSOL 3.5a result: "The maximum contact pressure obtained with COMSOL Multiphysics is 3581 MPa"; contact length "evaluated at 6.31 mm". (The 6.4 document compares penalty, augmented Lagrangian (2 variants) and Nitsche in a plot only, no numbers.)

### 6.2 Ansys VM63 - Static Hertz contact, sphere on rigid plane - FULL (contact radius only)

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM63.html (Timoshenko & Goodier, Theory of Elasticity, 3rd ed., 1970, pp. 409-413, art. 140)

Definition: sphere radius r = 8 mm, E = 1000 N/mm², ν = 0.3, pressed against a rigid flat plane with F = (30 x 2π) N; axisymmetric; node-to-node contact CONTA178.

**Target:** contact radius a = **1.010 mm**; Ansys 1.011 (ratio 1.001). No pressure target on the page; derived (mine) Hertz peak pressure p0 = 3F/(2πa²) ≈ 88.3 N/mm² for a = 1.0096 mm (not a published target).

### 6.3 Ansys VM191 - Hertz contact between two cylinders - FULL (half-width and approach)

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM191.html (Chandrasekaran, Haisler, Goforth, Finite Elements in Analysis and Design 3, 1987, pp. 39-56)

Definition: R1 = 10 mm, E1 = 30000 N/mm², ν1 = 0.25; R2 = 13 mm, E2 = 29120 N/mm², ν2 = 0.3; frictionless, axes parallel, F = 3200 N/mm; "Plane stress condition is modeled using a unit thickness slice"; PLANE182/SOLID185 with CONTA175.

**Targets:** semi-contact length b = **1.20 mm**, approach d = **-0.4181 mm**. Ansys: b = 1.1609 (0.967) for all four variants; d = -0.4219 (1.009, PLANE182 aug. Lagrange), -0.4181 (1.000, PLANE182 Lagrange multiplier), -0.4280 (1.024) and -0.4190 (1.002) for SOLID185.

### 6.4 Ansys VM272 - 2D and 3D frictional Hertz contact of two half-cylinders (pressure distribution) - FULL (pressure part)

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM272.html (reference: "Two Dimensional Mortar Contact Methods for Large Deformation Frictional Sliding," IJNME Vol. 62, pp 1183-1225)

Definition: "Two parallel linear elastic half cylinders of radius R are pressed by a small distributed pressure p." R = 8.0 mm, E = 200.0 N/mm², ν = 0.3; p = 0.625 N/mm, then tangential q = 0.05851 N/mm; "The bottom of the lower cylinder is fixed in all directions."; 2D plane strain and 3D with unit thickness; load step 1 "a ramped normal pressure of 10 N", step 2 "a ramped tangential pressure of 0.93622 N". Friction coefficient: NOT CONFIRMED (not stated on the page).

**Targets: contact pressure vs position (after the normal step), units as printed (N/mm²)**

| x (mm) | 0.000 | 0.100 | 0.201 | 0.301 | 0.401 | 0.501 | 0.601 |
|---|---|---|---|---|---|---|---|
| Target | 9.3514 | 9.2494 | 8.9366 | 8.3896 | 7.5581 | 6.3317 | 4.3924 |
| Ansys 2D | 9.3579 | 9.2564 | 8.9485 | 8.4119 | 7.6037 | 6.4303 | 4.6428 |
| Ansys 3D | 9.4440 | 9.3478 | 9.0350 | 8.4910 | 7.6692 | 6.4495 | 4.5106 |

Ansys note: "Analytic results approach zero more rapidly than computed results toward the end of the contact interface." Check, derived (mine): line-contact Hertz with F = 10 N per mm, E* = E/(2(1−ν²)) = 109.89 N/mm², R* = R/2 = 4 mm gives p_max = sqrt(F·E*/(π·R*)) = 9.351 and half-width 0.681 mm, matching the target column.

---

## 7. Explicit dynamics / impact

### 7.1 Taylor impact, OFHC copper rod at 190 m/s (Ansys LS-DYNA VM-LSDYNA-SOLVE-027 / -028 set-up, Johnson & Cook test data) - FULL for the experimental target; LS-DYNA numbers NOT CONFIRMED

Sources
- Ansys LS-DYNA VM, 3D: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-solve-027.html ; 2D axisymmetric: .../vm-lsdyna-solve-028.html ; Workbench twins https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/wb_vm/vm-exd-mech-002.html and vm-exd-mech-003.html
- Ansys public input decks (2026 R1 zip; entries VM-LSDYNA-SOLVE-027/3D_Taylor_Cylinder_Impact.k and VM-LSDYNA-SOLVE-028/2D_Taylor_Cylinder_Impact.k): https://ansyshelp.ansys.com/public/views/secured/Doc_Assets/Release/v261/VM2026R1_LS-Dyna.zip (in the 2025 R2 zip the Taylor decks sit under SOLVE-023/024)
- Experimental target: Zerilli & Armstrong, J. Appl. Phys. 61, 1816 (1987), Table III: https://zenodo.org/records/1232906/files/article.pdf (I re-extracted the text layer and checked the 190 m/s row)
- Code comparison cited by Ansys: Lacy et al. 2008 (INL/CON-08-13727): https://digital.library.unt.edu/ark:/67531/metadc902615/m2/1/high_res_d/940073.pdf

Definition (Ansys page): "an OFHC copper cylinder, 0.762 cm in diameter and 2.54 cm in length, impacts a rigid plate at 19000 cm/s. The simulation time is 8 x 10-5 s." 3D: "A quarter of the cylinder is modeled due to symmetry", ELFORM 1 hexes, rigid plate shells "CON1 = 7 and CON2 = 7", "CONTACT_AUTOMATIC_SURFACE_TO_SURFACE soft = 2"; 2D: axisymmetric ELFORM 15 with CONTACT_2D_AUTOMATIC_SURFACE_TO_SURFACE. Workbench twins: "A 0.2 mm element size" (3D), "~0.15 mm" (2D); "No theoretical solution. Experimental results and code-comparisons are available".
Material from the deck (g-cm-s units; SI conversion by the research pass): *MAT_JOHNSON_COOK RO 8.96 (8960 kg/m³), G 4.77E11 (47.7 GPa), E 1.17E12 (117 GPa), PR 0.33, A 8.963E8 (89.63 MPa), B 2.9164E9 (291.64 MPa), N 0.31, C 0.025, M 1.09, TM 1356, TR 300, EPSO 1.0, CP 3830000 (383 J/kg·K), SPALL 2.0; *EOS_GRUNEISEN C 394000 (3940 m/s), S1 1.489, GAMMA0 2.02, A 0. Rigid plate RO 10.0, E 3.0E12, PR 0.3. *INITIAL_VELOCITY -19000 cm/s; *CONTROL_TERMINATION 8.0E-5 s. Mesh in the 3D deck: 26,162 hexes, edge 0.145-0.309 mm (the deck also carries 328,526 unused nodes); 2D deck: 2,032 quads (16 radial x 127 axial).

Ansys result statement (no numbers): "The cylinder radius in the impact plane agrees closely with the experimentally obtained values ... The final cylinder length in this simulation is greater than that of the experimental value, but it agrees closely with the length calculated by other simulation programs using the same material model for copper." Lacy 2008 shows code results (ABAQUS, LS-DYNA, CTH, ALEGRA, ALE3D, AUTODYN, RADIOSS) only in figures: per-code numbers NOT CONFIRMED.

**Targets** (Zerilli & Armstrong Table III: "initial length L0 = 25.4 mm, initial radius Ro = 3.81 mm. Lf is the final length of the cylinder and Rf is the final radius of the impacted end. The numbers in parentheses are the percent deviation from the experimental values.")

| Impact velocity | Experiment Lf/L0 | Experiment Rf/R0 | J-C model (Eq. 1) Lf/L0 | J-C Rf/R0 | Z-A model (Eq. 21) Lf/L0 | Z-A Rf/R0 |
|---|---|---|---|---|---|---|
| 190 m/s | 0.638 | 1.78 | 0.682 (+7) | 1.92 (+8) | 0.658 (+3) | 1.77 (-0) |
| 146 m/s | 0.736 | 1.40 (OCR "lAO") | 0.778 (+6) | - | 0.750 (+2) | 1.49 (+6) |
| 130 m/s | 0.770 | 1.30 | 0.812 (+5) | 1.48 (+13) | 0.784 (+2) | 1.41 (+8) |

At 190 m/s: experimental Lf = 16.21 mm and Rf = 6.78 mm (derived). Z-A quote: "For OFHC copper: A = 90 MPa, B = 292 MPa, n = 0.31, C = 0.025, and m = 1.09." and "the cylinder impact data for OFHC copper reported by Wilkins and Guinan differ by about ten percent from that reported by Johnson and Cook". Wilkins & Guinan (1973) numbers themselves: NOT CONFIRMED (not opened). Diameter caveat: Lacy 2008 writes "0.381 cm (0.15 in) diameter", which conflicts with the deck, Z-A ("Ro = 3.81 mm") and Banerjee (D0 = 7.62 mm); 0.381 cm is the radius.

Test note: a Johnson-Cook model reproduces the experiment only to about +7 % in length and +8 % in footprint radius (Z-A's own EPIC-2 run), so compare SolverStudio/OpenRadioss against the J-C simulation column with a loose band, and against experiment with 10 %.

### 7.2 Abaqus Benchmarks 1.3.10 "Impact of a copper rod" (227 m/s, elastic-perfectly plastic) - FULL (code-to-code target)

Sources: https://ceae-server.colorado.edu/v2016/books/bmk/ch01s03ach29.html (same table at https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-rodimpact.htm); decks https://ceae-server.colorado.edu/v2016/books/eif/rodimpac2d.inp and rodimpac2d_j_c.inp

Definition: "The problem consists of a 32.4 mm long cylindrical rod with a radius of 3.2 mm, impacting a rigid wall with an initial velocity of 227 m/sec." "Young's modulus of 110 GPa and Poisson's ratio of 0.3. The density is 8970 kg/m 3"; "perfectly plastic material model is used with a yield stress of 314 MPa"; frictionless wall modelled as zero axial displacement at the impact end; end time 80 µs (deck "*DYNAMIC, EXPLICIT , 80.E-6"); meshes "10 × 36 mesh of axisymmetric quadrilateral elements (type CAX4R)" or "2700 solid elements of type C3D8R" on a quadrant.

**Results (mm)**

| Case | Shortening | Widening |
|---|---|---|
| CAX4R | -13.11 | 6.006 |
| CAX4R CS / ES / MS | -13.12 / -13.15 / -13.11 | 6.063 / 5.521 / 6.020 |
| C3D8R | -13.10 | 5.528 |
| C3D8R MS / OCS / CVS / OES / AES | -13.10 / -13.11 / -13.13 / -13.18 / -13.18 | 5.532 / 5.552 / 5.945 / 5.59 / 5.58 |
| CAX6M | -13.13 | 5.987 |
| C3D10M | -12.71 | 5.988 |

Final length ≈ 19.29 mm (derived). "The predicted maximum effective plastic strain for the scaled case is 5.876". Widening spans 5.52-6.06 mm across element types, so use a wide tolerance on it. The Johnson-Cook deck variant has no published result (NOT CONFIRMED).

### 7.3 Altair OptiStruct OS-V 1200 "Bar Impact, Taylor Test" (steel, compared with tests) - PARTIAL

Source: https://help.altair.com/hwsolvers/os/topics/solvers/os/bar_impact_taylor_test_verification_r.htm (test reference Calleja et al. 1985, not opened)

Definition: "Cylindrical bar: length L = 16mm, radius R = 4mm"; quarter model, CHEXA "(32 elements along its length and 8 elements along its radius). The bar to target contact is frictionless."; "Young's modulus 2.10E+05 N/mm 2", ν 0.3, "Density 7.85E-09 ton/mm 3", Johnson-Cook "A 350 B 1000 n 0.65 C 0.07 m 1". Velocities 120, 176, 266 m/s (text typo "120.170 and 266 m/s"). End time, reference strain rate, thermal terms: NOT CONFIRMED.

**Targets (test) vs OptiStruct (mm)**: 120 m/s length 15.3 vs 15.1 (-1.30 %); 176 m/s length 14.6 vs 14.320 (-1.90 %), forward radius 4.8 vs 4.753 (-1.04 %), mid-length radius 4.1 vs 4.128 (+0.68 %); 266 m/s length 13.3 vs 12.980 (-2.40 %), forward radius 5.5 vs 5.362 (-2.50 %), mid-length radius 4.2 vs 4.335 (+3.21 %). "The dimensions of the deformed bar differ from the real test values by less than 5%."

### 7.4 Ansys LS-DYNA VM-LSDYNA-SOLVE-061 / MAPDL VM65 - Ball dropped onto a flexible surface - FULL (analytic)

Sources: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-solve-061.html ; https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM65.html

Definition: "rigid ball of mass (m = 0.5 lbf-s 2 /in) dropped from a height (h = 1 in) onto a flexible surface of stiffness (k = 1973.92 lbf/in)", g = 386 in/s²; LS-DYNA deck: 1 x 1 in shell (t 0.001, MAT_ELASTIC E 3.0E7, ν 0) with CONTACT_NODES_TO_SURFACE whose penalty factor SLSFAC = 2.79154E-4 reproduces k; "A termination time of 0.11 s".

**Targets vs LS-DYNA (VM65 targets / MAPDL in brackets)**

| Quantity | Target | LS-DYNA | Error |
|---|---|---|---|
| Time at impact | 0.071982 s | 0.071998 | 0.02 % [0.07198 / 0.072] |
| Z at impact | -1.0000 in | -1.0005 | 0.05 % [-1.0000 / -0.9991] |
| Velocity at impact | -27.785 in/s | -27.791 | 0.02 % [-27.79 / -27.76] |
| KE at impact | 193.00 lbf-in | 193.10 | 0.05 % [193.00000 / 192.64604] |
| Time of max displacement | 0.10044 s | 0.10000 | -0.44 % [0.10037 / 0.10100] |
| Max Z | -1.5507 in | -1.5505 | -0.01 % [-1.5506 / -1.5503] |

### 7.5 Ansys LS-DYNA VM-LSDYNA-IMPACT-001 - Rubber sphere dropped on a steel plate (coefficient of restitution) - FULL

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-impact-001.html (deck main.k in the VM zip; experimental reference Wang 2025, not opened)

Definition: sphere D = 60 mm, *MAT_HYPERELASTIC_RUBBER (MAT_077_H) "Density = 1150 kg/m 3 Poisson's ratio = 0.49 C10 = 0.598 MPa C01 = 0.1495 MPa G 1 = 10 MPa β 1 = 920 (s -1 )"; plate 80 x 80 x 20 mm *MAT_RIGID (7850 kg/m³, E 200 GPa, ν 0.3), bottom nodes fixed; gravity; *CONTACT_AUTOMATIC_SURFACE_TO_SURFACE, friction 0; release gap 0.01 mm with initial velocity "0.2 m → 1.8254 m/s 0.4 m → 2.6935 m/s 0.8 m → 3.8859 m/s"; hexes ELFORM 1, hourglass "Type 6 (Belytschko-Binderman) with a scaling coefficient QM = 1.0"; deck termination 0.003 s; COR from rigid-body z-velocity after/before.

**Targets (COR) vs LS-DYNA**: H = 0.2 m: 0.5912 vs 0.6064 (2.57 %); 0.4 m: 0.6399 vs 0.6252 (-2.30 %); 0.8 m: 0.6619 vs 0.6458 (-2.43 %).

### 7.6 Ansys LS-DYNA VM-LSDYNA-IMPACT-004 (+002/003/005) - Split-Hopkinson bar elastic wave - FULL (analytic)

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-impact-004.html

Definition (004, 3D compressive): "Bar and striker diameter (D) = 20 mm", "Bar length (Lb) = 1800 mm", "Striker length (Ls) =300 mm", gap 0.1 mm, "Initial velocity (Vs) = 15 mm/ms"; E = 210 GPa, ν = 0.3, ρ = 7.8e-6 kg/mm³ (MAT_ELASTIC); elements "a length of 3 mm in the axial direction"; "termination time of 0.6 ms"; stress read at "an element located at 1,000 mm from the impact surface".

**Targets:** wave speed "5,189 mm/ms"; first compressive stress 0.3035 GPa (LS-DYNA 0.3036, 0.03 %); pulse duration 0.1156 ms (LS-DYNA 0.1180, 2.05 %). Check, derived: ρcV/2 = 0.30354 GPa, 2Ls/c = 0.11563 ms. Siblings (research pass): 002 3D tensile (flanged) 0.1518 → 0.1517 GPa, 0.1156 → 0.1170 ms; 003 2D tensile 0.1518 → 0.1522, 0.1156 → 0.1160; 005 2D compressive 0.3035 → 0.3045, 0.1156 → 0.1175.

### 7.7 Drop test with a published target - Ansys VM-LSDYNA-WB-002 "Drop Analysis of a Block Onto a Spring Scale" - PARTIAL (target basis unclear)

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-wb-002.html (reference Beer & Johnston 1962, p. 635)

Definition: "A 30 kg block is dropped from a height of 2 m onto a 10 kg pan of a spring scale. The maximum deflection of the pan will be determined for a spring with a stiffness of 20 kN/m." Block "Base = 1 m Width = 1 m Height = .5m", "E = 207 GPa ρ = 60 kg/m 3 υ = .29"; pan "Base = 2 m Width = 2 m Height = .25 m", "ρ = 10 kg/m 3"; spring "Length = 6m"; "g = 9.81 m/sec 2". End time and element details are only in the .wbpz (NOT CONFIRMED).

**Target:** "Maximum Uy of Pan | -0.25 | -0.2463 | –1.476" (target, Workbench LS-DYNA, error %; units m implied). Flag (derived, research pass): a perfectly plastic block-pan impact with energy balance gives 0.2253 m below the static position (0.2302 m from the unstretched spring), so the -0.25 target's derivation is unclear; use with a loose tolerance or rederive.

### 7.8 OpenRadioss lineage regression deck (OpenCourant QA `ALE2D/bar2_v41`) - regression only

Source: https://raw.githubusercontent.com/OpenCourant/OpenCourant/HEAD/qa-tests/miniqa/ALE2D/bar2_v41/data/ (readme.txt, ref.extract, BAR2V41B_0000.rad, BAR2V41B_0001.rad). The OpenRadioss GitHub organisation now lists no repositories; OpenCourant describes itself as "Homepage of the Community Fork of OpenRadioss".
"Description : ALE 2D IMPACT 227M/S TEST ALE ELASTOPLAST": /MAT/LAW3 copper ρ 8.93, E 1.17, ν 0.35, a 0.004, b 0.001, n 1.0, initial velocity -0.0227, run to 80 (deck units consistent with g-cm-µs, i.e. 117 GPa, 400 MPa yield, 227 m/s; derived), 2D axisymmetric ALE, R 0.32 x L 3.24. Reference output: "TIME 7.9210e+01", "IENERGY 3.7010e-04", "KENERGYT 9.7670e-08", "ERROR -2.0". Only energies are published (no final length or radius). Licence: "# Model is licensed by Holder under CC BY-NC 4.0" (matters if SolverStudio ships the deck).

### 7.9 Also found (brief)
- Radioss RD-E 0700 Pendulums (Newton's cradle): "analytical potential energy in the system is 73.1365 mJ"; "The maximum kinetic energy of Ball 5 just prior to contact with the other balls is 73.135 mJ." https://help.altair.com/hwsolvers/rad/topics/solvers/rad/pendulum_example_r.htm
- Radioss RD-E 0902 two-ball collision: V1' 0.731 vs .731 m/s analytic, V2' 0.969 vs 0.977 m/s, angles 42.27° vs 44.72° and 26.75° vs 26.48° (angle definitions only in a figure: NOT CONFIRMED). https://help.altair.com/hwsolvers/rad/topics/solvers/rad/billiards_collision_two_balls_example_r.htm
- LS-DYNA Examples "Taylor Bar B" (https://lsdyna.ansys.com/bar-b/): deck only (ρ 8930, E 1.17E11, ν 0.35, σy 4E8, Et 1E8, v -280, end 3.0E-5), no results.
- Classic Wilkins-type 227 m/s copper bar (E 117 GPa, 400/100 MPa bilinear): published final length / mushroom radius NOT CONFIRMED from any opened page.
- Ansys LS-DYNA VM-LSDYNA-SOLVE-020 (elasto-plastic rectangular beam) target 36000 psi = LS-DYNA 36000; SOLVE-021 (plastic compression of a pipe assembly) loads 1.0244E6 / 1.262E6 / 1.262E6 lb vs 1.0237E6 / 1.2614E6 / 1.2608E6 (research pass; pages at .../lsdyna_vm/vm-lsdyna-solve-020.html and -021.html).

---

## 8. CFD

Access notes: featflow.de now redirects to https://wwwold.mathematik.tu-dortmund.de/~featflow/... ; the NASA Turbulence Modeling Resource moved ("As of 02/24/2026, the entire TMR site has been relocated to GitHub") to https://tmbwg.github.io/turbmodels/ .

### 8.1 Schäfer & Turek (1996) DFG benchmark 2D-1 - steady laminar flow past a cylinder, Re = 20 - FULL

Sources
- Original paper "Benchmark Computations of Laminar Flow Around a Cylinder", M. Schäfer and S. Turek (with F. Durst, E. Krause, R. Rannacher), Notes Num. Fluid Mech. 52, Vieweg 1996: https://www2.karlin.mff.cuni.cz/~hron/NMMO403/dfg_benchmark_results.pdf (text layer checked locally for Table 3)
- FeatFlow reference page: https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html
- Ansys LS-DYNA ICFD VM-LSDYNA-FLUID-003: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-fluid-003.html

Geometry: channel [0, 2.2] x [0, 0.41] m; cylinder D = 0.1 m centred at (0.2, 0.2) (Fig. 1 labels "0.1m 0.16m 0.15m 0.15m 2.2m": deliberately off-centre, 0.15 m below / 0.16 m above). "H = 0.41 m is the channel height and D = 0.1 m is the cylinder diameter."
Fluid: "The kinematic viscosity is deﬁned as ν = 10−3 m2/s, and the ﬂuid density is ρ = 1.0 kg/m3."
BCs: inflow "U(0, y) = 4Umy(H −y)/H2, V = 0 with Um = 0.3 m/s, yielding the Reynolds number Re = 20." with "Re = UD/ν with the mean velocity U(t) = 2U(0, H/2, t)/3" (Umean = 0.2 m/s); no-slip on walls and cylinder; "outﬂow condition can be chosen by the user" (FeatFlow uses "do-nothing").
Quantities: cD = 2F_D/(ρ·Umean²·D), cL = 2F_L/(ρ·Umean²·D) (forces = pressure + viscous); "La = xr −xe, where xe = 0.25 is the x-coordinate of the end of the cylinder"; ΔP = P(0.15, 0.2) − P(0.25, 0.2) ("(xa, ya) = (0.15, 0.2) and (xe, ye) = (0.25, 0.2)").

**Targets** - paper Table 3 "estimated intervals for the “exact” results"

| Quantity | Lower | Upper | FeatFlow reference (Nabh 1998, spectral) |
|---|---|---|---|
| cD | 5.5700 | 5.5900 | 5.57953523384 |
| cL | 0.0104 | 0.0110 | 0.010618948146 |
| La | 0.0842 | 0.0852 | - (NOT CONFIRMED beyond the interval) |
| ΔP | 0.1172 | 0.1176 | 0.11752016697 |

Vendor result, LS-DYNA ICFD (target = mean of the interval bounds; mesh: boundary elements 0.008, cylinder 0.0005, boundary layer 5 on cylinder / 3 on channel): cD 5.5698 vs 5.5800 ("0,18%"), cL 0.0108 vs 0.0107 (0.94 %), ΔP 0.1174 vs 0.1174 (0 %); La not reported. Page defect: its property table says "Um = 0.3" but its text says "Um = 1.5"; 0.3 is the paper value. COMSOL Re = 20 numbers: NOT CONFIRMED (the current Application Library "cylinder_flow" is the Re = 100 case and prints no values).

### 8.2 Schäfer & Turek 2D-2 (Re = 100, periodic), 2D-3 (unsteady, Re(t) ≤ 100) and 3D-1Z (Re = 20) - PARTIAL (intervals confirmed; vendor data partly)

- 2D-2: same geometry, "Um = 1.5 m/s, yielding the Reynolds number Re = 100"; St = D·f/Umean; ΔP at t0 + 1/(2f) where t0 is the cLmax state. Paper Table 4 intervals: cDmax 3.2200-3.2400, cLmax 0.9900-1.0100, St 0.2950-0.3050, ΔP 2.4600-2.5000. FeatFlow example (Q2/P1disc, Crank-Nicolson, level 6, k = 1/200): max cD 3.2200, max cL 0.9859 (below the paper's lower bound), St 0.30188 (https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark2_re100.html). No commercial 2D-2 numbers found.
- 2D-3: "U(0, y, t) = 4Umy(H −y) sin(πt/8)/H2, V = 0 with Um = 1.5 m/s, and the time interval is 0 ≤t ≤8 s". Paper Table 5 intervals: cDmax 2.9300-2.9700, cLmax 0.4700-0.4900, ΔP(t = 8 s) -0.1150 to -0.1050. FeatFlow level 6 (Δt = 1/1600): cDmax 2.9437637214 at t = 3.9365625, cLmax 0.47748781595 at t = 5.6928125, ΔP(8) printed "0.11154138872" (positive; sign conflict with the paper unresolved). LS-DYNA VM-LSDYNA-FLUID-004 (row labels are images; by value they are cDmax, cLmax, ΔP(8)): 2.9399 vs 2.9500, 0.4760 vs 0.4800, -0.1118 vs -0.1100 (https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-fluid-004.html).
- 3D-1Z: square channel H = 0.41, D = 0.1, "U(0, y, z) = 16Umyz(H −y)(H −z)/H4 ... with Um = 0.45 m/s, yielding the Reynolds number Re = 20"; cD = 2F/(ρ·Umean²·D·H); ΔP between (0.45, 0.20, 0.205) and (0.55, 0.20, 0.205). Paper Table 7: cD 6.0500-6.2500, cL 0.0080-0.0100, ΔP 0.1650-0.1750. LS-DYNA VM-LSDYNA-FLUID-006: cD 6.1244 vs 6.1500, cL 0.0088 vs 0.0090, ΔP 0.17004 vs "0.1750" (that target is the upper bound, not the mean 0.1700; printed errors 1.41 / 1.57 / 2.83 % do not match the printed values).

### 8.3 Lid-driven cavity - Ghia, Ghia & Shin (1982), J. Comput. Phys. 48, 387-411 - FULL

Sources: original paper scan (OCR layer) https://raw.githubusercontent.com/nilot-pal/Lid-driven-cavity/main/ghia1982.pdf (Table I p. 398, Table II p. 399); cross-checked cell by cell against the transcriptions https://gist.github.com/ivan-pi/3e9326d18a366ffe6a8e5bfda6353219 , https://gist.github.com/ivan-pi/caa6c6737d36a9140fbcf2ea59c78b3c and (Re = 1000) https://gist.github.com/xuaoxiqi/6824605 . I re-extracted the OCR text and confirmed sample cells (0.84123, -0.21090, 0.17527, -0.24533, 0.05454, 0.65928, 0.37095; OCR garbles some glyphs, e.g. "0.7887 1", "AI.15662", "0.05 188").

Definition: "The laminar incompressible flow in a square cavity whose top wall moves with a uniform velocity in its own plane"; unit square, lid u = 1 at y = 1, all other walls no-slip; Re = U·L/ν. Grids: 129 x 129 uniform for Re ≤ 3200 (Re = 400 also 257 x 257), 257 x 257 for Re = 5000, 7500, 10000 (vorticity-stream function, coupled strongly implicit multigrid). Underscored entries in the paper are local extrema.

**Table I - u along the vertical centreline x = 0.5**
```
pt   y       Re=100    400       1000      3200      5000      7500      10000
129  1.0000  1.00000   1.00000   1.00000   1.00000   1.00000   1.00000   1.00000
126  0.9766  0.84123   0.75837   0.65928   0.53236   0.48223   0.47244   0.47221
125  0.9688  0.78871   0.68439   0.57492   0.48296   0.46120   0.47048   0.47783
124  0.9609  0.73722   0.61756   0.51117   0.46547   0.45992   0.47323   0.48070
123  0.9531  0.68717   0.55892   0.46604   0.46101   0.46036   0.47167   0.47804
110  0.8516  0.23151   0.29093   0.33304   0.34682   0.33556   0.34228   0.34635
 95  0.7344  0.00332   0.16256   0.18719   0.19791   0.20087   0.20591   0.20673
 80  0.6172 -0.13641   0.02135   0.05702   0.07156   0.08183   0.08342   0.08344
 65  0.5000 -0.20581  -0.11477  -0.06080  -0.04272  -0.03039  -0.03800   0.03111*
 59  0.4531 -0.21090  -0.17119  -0.10648  -0.86636* -0.07404  -0.07503  -0.07540
 37  0.2813 -0.15662  -0.32726  -0.27805  -0.24427  -0.22855  -0.23176  -0.23186
 23  0.1719 -0.10150  -0.24299  -0.38289  -0.34323  -0.33050  -0.32393  -0.32709
 14  0.1016 -0.06434  -0.14612  -0.29730  -0.41933  -0.40435  -0.38324  -0.38000
 10  0.0703 -0.04775  -0.10338  -0.22220  -0.37827  -0.43643  -0.43025  -0.41657
  9  0.0625 -0.04192  -0.09266  -0.20196  -0.35344  -0.42901  -0.43590  -0.42537
  8  0.0547 -0.03717  -0.08186  -0.18109  -0.32407  -0.41165  -0.43154  -0.42735
  1  0.0000  0.00000   0.00000   0.00000   0.00000   0.00000   0.00000   0.00000
```

**Table II - v along the horizontal centreline y = 0.5**
```
pt   x       Re=100    400       1000      3200      5000      7500      10000
129  1.0000  0.00000   0.00000   0.00000   0.00000   0.00000   0.00000   0.00000
125  0.9688 -0.05906  -0.12146  -0.21388  -0.39017  -0.49774  -0.53858  -0.54302
124  0.9609 -0.07391  -0.15663  -0.27669  -0.47425  -0.55069  -0.55216  -0.52987
123  0.9531 -0.08864  -0.19254  -0.33714  -0.52357  -0.55408  -0.52347  -0.49099
122  0.9453 -0.10313  -0.22847  -0.39188  -0.54053  -0.52876  -0.48590  -0.45863
117  0.9063 -0.16914  -0.23827* -0.51550  -0.44307  -0.41442  -0.41050  -0.41496
111  0.8594 -0.22445  -0.44993  -0.42665  -0.37401  -0.36214  -0.36213  -0.36737
104  0.8047 -0.24533  -0.38598  -0.31966  -0.31184  -0.30018  -0.30448  -0.30719
 65  0.5000  0.05454   0.05186   0.02526   0.00999   0.00945   0.00824   0.00831
 31  0.2344  0.17527   0.30174   0.32235   0.28188   0.27280   0.27348   0.27224
 30  0.2266  0.17507   0.30203   0.33075   0.29030   0.28066   0.28117   0.28003
 21  0.1563  0.16077   0.28124   0.37095   0.37119   0.35368   0.35060   0.35070
 13  0.0938  0.12317   0.22965   0.32627   0.42768   0.42951   0.41824   0.41487
 11  0.0781  0.10890   0.20920   0.30353   0.41906   0.43648   0.43564   0.43124
 10  0.0703  0.10091   0.19713   0.29012   0.40917   0.43329   0.44030   0.43733
  9  0.0625  0.09233   0.18360   0.27485   0.39560   0.42447   0.43979   0.43983
  1  0.0000  0.00000   0.00000   0.00000   0.00000   0.00000   0.00000   0.00000
```
Cells marked * are printed that way in the original and should be excluded from automated checks: Table I Re = 3200 at y = 0.4531 "-0.86636" (out of line with neighbours; -0.08636 likely, NOT CONFIRMED); Table I Re = 10000 at y = 0.5 "0.03111" (no minus sign in the scan); Table II Re = 400 at x = 0.9063 "-0.23827" (a transcriber notes it "is probably wrong"). Two cells were settled from the scan glyphs by the research pass where OCR and transcriptions disagreed: Re = 400, x = 0.5 is 0.05186; Re = 1000, x = 0.9063 is -0.51550. Grid coordinates satisfy (pt − 1)/128.

Vendor comparisons are qualitative only (no % error tables): COMSOL blog (2018) "the simulation results closely match the results from the literature for the entire range of Reynolds numbers" (https://www.comsol.com/blogs/how-to-solve-a-classic-cfd-benchmark-the-lid-driven-cavity-problem); Ansys Rocky SPH verification (Re = 100): "The relative errors are mostly below 30%" (https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/dem_vm/lid-driven-cavity.html); NASA WIND "eyeball comparison" (https://www.grc.nasa.gov/www/wind/valid/cavity/cavity.html). No Ansys Fluent/CFX cavity case exists in the Fluids VM (VMFL001-078).

### 8.4 Turbulent backward-facing step - Driver & Seegmiller (1985) - FULL (target); vendor numbers from NASA codes and OpenFOAM

Sources
- NASA TMR validation case: https://tmbwg.github.io/turbmodels/backstep_val.html (+ backstep_val_sa.html, backstep_val_sst.html, backstep_grids.html)
- NASA GRC NPARC/WIND validation: https://www.grc.nasa.gov/www/wind/valid/backstep/backstep01/backstep01.html
- Ansys Fluids VM VMFL027 "Turbulent Flow Over a Backward-Facing Step": https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/fbu_vm/Hlp_VMFL027.html
- SimScale (OpenFOAM) validation: https://www.simscale.com/docs/validation-cases/flow-reattachment-flow-over-a-backward-facing-step/
- Experiment: Driver & Seegmiller, "Features of Reattaching Turbulent Shear Layer in Divergent Channel Flow", AIAA J. 23(2), 1985, pp. 163-171, doi 10.2514/3.8890 (zero-deflection top wall case).

Experiment definition: step height "H is 0.5 inches" (12.7 mm); "(Uref = 44.2 m/s)"; "step height to tunnel exit height ratio of 1:9" (expansion ratio 9/8); TMR: "(M=0.128)", "a Reynolds number of approximately 36,000 based on step height H", "Reynolds number based on boundary layer momentum thickness prior to the step is 5000", "boundary layer thickness prior to the step is approximately 1.5H", "The Uref is the reference velocity at the center-channel near x/H=-4". Experimental Cf, Cp and profiles (x/H = 1, 4, 6, 10) are downloadable from TMR (Backstep_validation/cf.exp.dat, cp.expnew.dat, profiles.exp.dat).

**Target:** "x/Hreattach = 6.26 +- 0.10" (TMR).

Code results for reattachment x/H

| Code / model | x/H | vs 6.26 (derived, mine) |
|---|---|---|
| NASA CFL3D/FUN3D, SA (2nd-finest grid) | "near x/H = 6.1" | -2.6 % |
| NASA CFL3D/FUN3D, SST-m | "near x/H = 6.50" | +3.8 % |
| NPARC k-e | 5.31 | -15.2 % |
| WIND k-e | 5.30 | -15.3 % |
| WIND k-e variable Cmu | 5.55 | -11.3 % |
| WIND SST | 6.43 | +2.7 % |
| SimScale OpenFOAM k-ω SST, wall functions, 550k cells | "6.84477 cm" = 5.39 H | -13.9 % (SimScale itself compares with "7.74 cm", which is 6.09 H, not 6.26 H) |

Ansys VMFL027 setup (H = 1 m, channel height 9 m, length 34 m, inlet 4H upstream and outlet 30H downstream, ρ = 1 kg/m³, μ = 0.0001 kg/m-s, "Reynolds number based on the step-height is about 37,400", fully developed turbulent inlet, realizable k-ε) reports only Cf plots: Ansys numeric reattachment NOT CONFIRMED. NPARC grid: "A 238 x 185 single-zone mesh ... from x/H = -105 to +50" (y+ = 1).

Alternative with a vendor number (different experiment): COMSOL "turbulent_backstep" (Kim, Kline & Johnston 1980 / NAFEMS; https://doc.comsol.com/6.4/doc/com.comsol.help.models.cfd.turbulent_backstep/turbulent_backstep.html): step S = 0.0381 m, inlet channel 2S, outlet 3S, L1 = 0.3048 m, L2 = 1.3335 m, ρ = 1.23, μ = 1.79e-5, "The Reynolds number based on Uav and the step height, S, is 47625", k-ε with wall functions: "the recirculation length normalized by the step height becomes close to 6.7"; "Ref. 2 gives an experimental result of 7.1"; NAFEMS range "between 6.12 and 7.24".

### 8.5 Laminar Poiseuille pipe flow - Ansys VMFL005 - FULL

Source: https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/fbu_vm/Hlp_VMFL005.html (reference White, Fluid Mechanics, 3rd ed.)

Definition: "Length of the pipe = 0.1 m"; "Radius of the pipe = 0.00125 m"; "Density = 1 kg/m3"; "Viscosity = 1e-5 kg/m-s"; fully developed inlet with "average velocity of 2.00 m/s"; "Reynolds number based on the tube diameter is 500."; axisymmetric half domain; "Hagen-Poiseuille equation is used to determine the pressure drop analytically."

**Target:** pressure drop "10. 24" Pa (= 8μLV/R², derived check). Fluent 10.22 (0.998), CFX 10.49 (1.024).
Flag: LS-DYNA VM-LSDYNA-FLUID-005 (R = 0.5 m, L = 5 m, ρ = 1, μ = 0.2, uniform U = 1 m/s inflow) prints target 12.65 for the inlet-outlet pressure jump, which does not follow from Hagen-Poiseuille (32 Pa); NOT CONFIRMED, do not use.

### 8.6 Related cylinder cases (brief)
- Ansys VMFL023 (unconfined cylinder, Re = 100: D = 2 m, ρ = 1, μ = 0.02, U = 1 m/s): Strouhal target 0.165; Fluent 0.178 (ratio 1.1), CFX 0.167 (1.01). https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/fbu_vm/Hlp_VMFL023.html
- Ansys LS-DYNA VM-LSDYNA-FLUID-002 (unconfined, D = 1, V = 1, ρ = 1, free-slip sides; Park, Kwon & Choi 1998 data): total Cd target 2.01 at Re 20 (LS-DYNA 2.08), 1.51 at Re 40 (1.55), 1.33 at Re 100 (1.35); lift amplitude 0.3321 at Re 100 (0.328). https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/vm-lsdyna-fluid-002.html

---

## 9. Magnetics

### 9.1 Analytic on-axis B of an axially magnetised cylinder and block magnet - FULL (formula; no printed numeric example)

Source: supermagnete FAQ "How do you calculate the magnetic flux density": https://www.supermagnete.de/eng/faq/How-do-you-calculate-the-magnetic-flux-density (cites Camacho & Sosa, "Alternative method to calculate the magnetic field of permanent magnets with azimuthal symmetry", via researchgate). Cross-check derivation (cylinder, x measured from the magnet centre): LMU Munich https://www2.didaktik.physik.uni-muenchen.de/sims/magneticfield/general/herleitung_en.html

- Cylinder (disc or rod), on the symmetry axis: "B = \frac{B_r}{2}\left(\frac{D+z}{\sqrt{R^2+(D+z)^2}}-\frac{z}{\sqrt{R^2+z^2}}\right)" - "z: Distance from a pole face on the symmetry axis", "D: Thickness (or height) of the cylinder", "R: Semi-diameter (radius) of the cylinder", "Br: Remanence field, independent of the magnet's geometry".
- Block / cube, on the symmetry axis: "B = \frac{B_r}{\pi}\left[arctan\bigg(\frac{LW}{2z\sqrt{4z^2+L^2+W^2}}\bigg)- arctan\bigg(\frac{LW}{2(D+z)\sqrt{4(D+z)^2+L^2+W^2}}\bigg)\right]" - "L: Length of the block", "W: Width of the block", "D: Thickness (or height) of the block" (D is the magnetisation direction).
- The page also gives ring and sphere forms (ring = difference of two cylinders with Ra and Ri; sphere "B = B_r\frac{2}{3}\frac{R^3}{(R+z)^3}" with z from the sphere surface). "The unit of length can be selected arbitrarily, as long as it is the same for all lengths."
- Assumptions (implicit in the formulas): uniform rigid magnetisation (recoil permeability 1), magnet in free space, field component along the axis.
- K&J Magnetics pages (kjmagnetics.com) returned HTTP 403: NOT CONFIRMED from that source. No printed worked example was found (supermagnete's spreadsheet has all inputs zero); its grade table lists "N42 | 1.29 | 1.32" (Tesla | Max).

Test values, **derived (mine)**, Br = 1.29 T (N42 row above), mm units:

| Magnet | B at z = 0 (pole face) | B at z = 5 mm |
|---|---|---|
| Cylinder R = 5, D = 10 | 0.57691 T | 0.15582 T |
| Block 10 x 10 x 10 (z -> 0+) | 0.56232 T | 0.17387 T |

Use: SolverStudio magnetostatic run (magnet with Br = 1.29 T, μr = 1, large air box or open boundary) vs these closed forms along the axis.

### 9.2 Ansys VM169 - Permanent magnet circuit with an air gap - FULL

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM169.html (input listing Hlp_V_VM169TXT.html; reference F. C. Moon, Magneto-Solid Mechanics, Wiley 1984, p. 275)

Definition: "A permanent magnet circuit consists of a highly permeable core, a permanent magnet ..., and an air gap. Assuming an ideal circuit with no flux leakage, determine the magnetic flux density and field intensity in the permanent magnet and the air gap." "Br = 1.0 T", "Hc = 150,000 A/m", "Θ = -30° (X-Z plane)" (magnetisation direction), "μr = 1 x 105 (iron)", "Lm = .03 m", "Lg = .001 m", "hL = .03 m", "t = .01 m". Magnet relative permeability in the listing: "MP,MURX,3,5.30504". Half model with flux-normal condition on the symmetry plane, flux-parallel elsewhere; SOLID98, "MAGSOLV,2" (RSP).

**Targets vs Ansys**

| Quantity | Target | Mechanical APDL | Ratio |
|---|---|---|---|
| \|B\| in magnet, T | .7387 | .7387 | 1.000 |
| \|H\| in magnet, A/m | 39150 | 39207.5541 | 1.001 |
| \|B\| in air gap, T | .7387 | .7386 | 1.000 |
| \|H\| in air gap, A/m | 587860 | 587791.6563 | 1.000 |

Check, derived (mine): μr,magnet = Br/(μ0·Hc) = 5.305; B = Br/(1 + μr·2Lg/Lm) = 0.73873 T; H_gap = B/μ0 = 587,861 A/m; H_magnet = (Br − B)/(μ0·μr) = 39,191 A/m (the target 39150 apparently uses rounded B). Note: the model has two air gaps of Lg each (half model mirrored).

### 9.3 TEAM Workshop Problem 23 - Forces in permanent magnets (measured) - PARTIAL

Source: Compumag TEAM 23 definition (N. Ida, J.P.A. Bastos): https://www.compumag.org/wp/wp-content/uploads/2018/06/problem23.pdf ; TEAM list: https://www.compumag.org/wp/team/ (only Problem 23 is a permanent-magnet problem in the list).

Definition (quoted): "Small magnet is a cylindrical magnet 0.8128mm long and 1.6mm in diameter." "Large magnet is a cylindrical magnet, 1.6mm long and 3mm in diameter". "The small coil is 1.524mm long, cylindrical, with inner diameter 1.524mm. 280 turns of #47 wire". "The large coil is 1.524mm long, cylindrical, with inner diameter 3.048mm." Table 1 (d1, d2, d3, l, coil res., wire length): "A 3.048 3.9624 2.9972 1.6 57 3m" / "B 1.524 3.175 1.6 0.8128 32 1.68m". Magnets: "A Samarium Cobalt, B Neodymium Iron Boron"; linear demagnetisation curves NdFeB "1.22 T" / "−820 kA/m", SmCo "1.02 T" / "−720 kA/m". Gap "varies between 0 and 0.6526mm, nominal is 0.33mm"; coil and magnet in "repulsion mode".

Measured targets (forces in "(N×9.81×10−3)" = gram-force), small pair / large pair:
- Table 2 (configuration A, gap "=0.254mm", force vs current): 10 mA: 0.048 / 0.226; 50 mA: 0.236 / 1.132; 100 mA: 0.472 / 2.269
- Table 3 (A, 50 mA, axial displacement mm): 0: 0.3758 / 1.4617; 0.254: 0.236 / 1.129; 0.514: 0.151 / 0.885
- Table 4 (A, restoring force vs side displacement): 0.500: 0.084 / 0.326
- Configuration B: 100 mA: 0.402 / 2.270; axial 0: 0.3147 / 1.4239; side 0.520: 0.086 / 0.354

Gaps: the gap symbol is missing from the PDF text; coil-resistance units NOT CONFIRMED (probably ohm); source caveat: "the demagnetization curves are not exact and are not measured for the samples for which the forces were measured." Experimental, so use a loose tolerance.

### 9.4 Other magnetics cases found (brief)
- Ansys VM171 "Permanent Magnet Circuit With an Elastic Keeper" (coupled magnetic-structural), https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM171.html: "B_r = 1 T", "H_c = 150,000 A/m", "µ_r = 5.305", "k = 3.30681 x 10^5 N/m", "h = .03 m w = .03 m t = .01 m a = .01 m"; targets displacement 0.00150 m and B 0.2496 T (PLANE13: 0.00149 / 0.24904; PLANE223: 0.001496 / 0.24947).
- Ansys LS-DYNA VM-LSDYNA-EMAG-005 "Lenz's Law: Magnet Through a Copper Pipe", https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/lsdyna_vm/Hlp_V_VM_L_EMAG005.html: magnetization "312739 A/m", magnet mass "0.0029914 kg", pipe inner radius "0.00785 m", magnet radius "0.00635 m", magnet thickness "0.00635 m", pipe thickness "0.0019 m", pipe length "0.0635 m", "ρ = 1.75∙10^-8 Ωm"; terminal velocity target 0.338 m/s, LS-DYNA 0.329, error 2.544 %. Formula (an image) NOT CONFIRMED.
- TEAM 20 (static force, nonlinear steel; LS-DYNA VM-LSDYNA-EMAG-008 and https://www.compumag.org/wp/wp-content/uploads/2018/06/problem20.pdf): B-H table and points P1(0, 0, 25.75), P2(12.5, 5, 25.75) confirmed; measured targets are in Takahashi et al., COMPEL 14(2/3) 1995: NOT CONFIRMED.
- COMSOL permanent-magnet models with an analytic/measured comparison and Ansys Maxwell/Simcenter public verification: NOT CONFIRMED (none found).

---

## 10. Electrostatics / DC current

### 10.1 Ansys VM49 - Electrostatic field of quadpole wires (open boundary) - FULL

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM49.html (listing Hlp_V_VM49TXT.html)

Definition: "Two wires of very small radius ... carry a positive charge, q_1, and are located on the X-axis at positive and negative distances, d ... Two wires ... carry a negative charge, q_2, and are located on the Y-axis". "Determine the electric potential, V, produced out to a radius of 470 mm". "ε _o = 8.85 x 10^-12 F/m", "d = 25.4 mm", "q_1 = +10^-6 C/m", "q_2 = -10^-6 C/m". PLANE121 + INFIN110 ("The infinite boundary is therefore modeled to 940 mm"); quarter model with flux-normal BCs on X = 0 and Y = 0.

**Targets: V (volts) at r = 470 mm vs angle from the x-axis**

| Angle | 0° | 9° | 18° | 27° | 36° | 45° | 54° | 63° | 72° | 81° | 90° |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Target | 105.05 | 99.90 | 84.98 | 61.74 | 32.46 | 0.0000 | -32.46 | -61.74 | -84.98 | -99.98 | -105.05 |
| Ansys | 105.79 | 100.62 | 85.59 | 62.18 | 32.69 | 0.0000 | -32.69 | -62.18 | -85.59 | -100.62 | -105.79 |

Ratios 1.01 throughout. Source typo: the 81° target is printed "-99.98" (page and listing); the line-charge formula V = Σ q_i/(2πε0)·ln(1/|r − r_i|) gives -99.905 (derived, mine; it also gives 105.046 at 0°).

### 10.2 Ansys VM51 - Electrostatic force between charged spheres - PARTIAL

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM51.html

Definition: "Two spheres with radii = 1 m, separated by a distance of 3 m"; "ε = 8.854E-12 F/m"; "Surface charge = 8.854 E-12 C/m^2"; "symmetry plane exists at Y = 0, at which a zero voltage constraint is imposed"; "q_1 = q_2 = 4* π* ε". Model radii "r_1 = 1.0 m | r_2 = 3.0 m | r_3 = 6.0 m | r_4 = 1.25 m" (meaning of r_3, r_4 only in the sketch: NOT CONFIRMED).

**Target:** YFORCE "-0.1236E-10" N; SOLID122 -0.1236E-10 (1.000), SOLID123 -0.1235E-10 (0.999). Check, derived (mine): q²/(4πε·3²) = 1.2363e-11 N.

### 10.3 Ansys VM120 - Microstrip transmission line capacitance - FULL (code-to-code target)

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM120.html (listing Hlp_V_VM120TXT.html; reference value from the EMGAP code)

Definition: "ε_0 = 8.85 x 10^-12 F/m", "ε_1 = 8.85 x 10^-11 F/m" (substrate, "MP,PERX,1,10"), "a = 10 cm", "b = 1 cm", "w = 1 cm", "V_1 = 1.5 v", "V_0 = 0.5 v". From the listing (derived, mine): half model, shield at y = 0, y = 10 cm and x = 5 cm, substrate 1 cm thick, zero-thickness strip at y = 1 cm over x = 0-0.5 cm, "CMATRIX,2,'CON',2,0" (symmetry factor 2).

**Target:** capacitance "178.1" pF/m; Ansys 179.2 (ratio 1.006).

### 10.4 COMSOL "Computing the Resistance of a Wire" (DC conduction) - PARTIAL

Source: https://doc.comsol.com/6.4/doc/com.comsol.help.models.acdc.simple_resistor/simple_resistor.html

Definition: "A 10 mm long section of copper wire with a radius of 0.5 mm"; "One end of the wire is grounded ... the other end is connected to a constant current source of 1 A, using the Terminal boundary condition."

**Result:** "The resistance of this 10 mm long wire is computed to be 0.212 mΩ., a value that agrees within 1% for all meshes." Gap: COMSOL's built-in copper conductivity is not printed (NOT CONFIRMED); 0.212 mΩ implies σ ≈ 6.0e7 S/m (derived, mine). For an exact test use R = L/(σ·π·r²) with your own σ.

### 10.5 Ansys VM117 - DC current in a resistor network - FULL

Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM117.html (LINK68 and CIRCU124)

Definition: "R_2-1 = 20 Ω | R_3-1 = 10 Ω | R_2-3 = 9 Ω | R_4-2 = 30 Ω | R_4-3 = 90 Ω", "V_o = 100 volts".

**Targets (Ansys equal, ratio 1.00):** V_2 = 28.0 V, V_3 = 19.0 V, I_2-1 = 1.4 A, I_3-1 = 1.9 A, I_2-3 = 1.0 A, I_4-2 = 2.4 A, I_4-3 = 0.9 A, I_1-4 = 3.3 A.

### 10.6 Also found (brief)
- Ansys VM311 "Electrostatic-Structural Analysis of a Cylindrical Capacitor" (https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM311.html): "a = 1 μm", "b = 2 μm", "L = 1 μm", "V_DC = 402.48 V", "ϵ_0 = 8.854 x10^-6 pF/μm"; capacitance at V_DC target 0.863125E-04 vs 0.86315E-04 (1.000029), target formula "C_TAR=2*PI*L*PER/LOG((B-U)/A)" (U = computed displacement); "The analytical value for the pull-in voltage is 559.23 V."
- COMSOL "Capacitance Matrix of Two Spheres" (https://www.comsol.com/model/capacitance-matrix-of-two-spheres-49751; formulas in https://www.comsol.com/blogs/how-to-calculate-a-capacitance-matrix-in-comsol-multiphysics): series C11 = Fab sinh u Σ[a sinh nu + b sinh (n+1)u]^-1, C12 = -(Fab/c) sinh u Σ[sinh nu]^-1, cosh u = (c² − a² − b²)/(2ab), F = 4πε0·1[m], with "a = 0.1, b = 0.3, and c = 0.5". COMSOL's numbers are only in screenshots (NOT CONFIRMED); derived (mine, 60 terms): C11 = 13.761 pF, C22 = 38.633 pF, C12 = -8.363 pF.

---

## 11. Acoustics

### 11.1 Rigid rectangular room eigenmodes (COMSOL "Eigenmodes of a Room", analytic table) - FULL

Source: https://doc.comsol.com/6.4/doc/com.comsol.help.models.mph.eigenmodes_of_room/eigenmodes_of_room.html

Definition: "a room with the dimensions 5 m by 4 m by 2.6 m"; air density 1.25 kg/m³, speed of sound 343 m/s; all walls sound hard (rigid). Mesh guidance: "6 second-order elements per wavelength", "an element size of 57 cm or less".

**Targets: analytical eigenfrequencies of the empty room (Hz), mode (i,l,m)**

| (1,0,0) | (0,1,0) | (1,1,0) | (0,0,1) | (2,0,0) | (1,0,1) | (0,1,1) | (2,1,0) | (0,2,0) | (1,1,1) | (1,2,0) | (2,0,1) | (3,0,0) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 34.3 | 42.9 | 54.9 | 66.0 | 68.6 | 74.3 | 78.7 | 80.9 | 85.8 | 85.8 | 92.4 | 95.2 | 103 |

The formula on the page is an image; f = (c/2)·sqrt((i/5)² + (l/4)² + (m/2.6)²) reproduces all 13 values (derived, mine; e.g. (1,0,1) = 74.35, (1,1,1) = 85.82). COMSOL's own FE run is of a furnished room ("74.9 Hz ... appears to be the (1,0,1) mode", "85.096" for (1,1,1)), so it is not a like-for-like vendor value.

### 11.2 Abaqus Benchmarks 2.4.1 - Acoustic modes of an enclosed cavity with a partition - FULL

Source: https://ceae-server.colorado.edu/v2016/books/bmk/ch02s04ach162.html (reference Petyt, Koopman & Pinnington, J. Sound Vib. 53, 71-82, 1977)

Definition (2D): "rectangular cavity of length 236 mm and height 113 mm and contains a rigid wall located halfway along the longer side ... The wall is 10 mm thick and extends from one side of the cavity halfway across to the other wall"; fluid "density is 1.0 kg/m^3" and "bulk modulus is 0.1183 MPa" (c = 343.95 m/s, derived, mine). Elements AC2D4, AC2D8.

**Targets (Hz)**

| Mode | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| Petyt calculated | 577 | 1450 | 1550 | 1610 | 1860 | 2160 |
| Petyt measured | 570 | 1470 | 1534 | 1555 | 1840 | 2120 |
| Abaqus AC2D8 | 586 | 1484 | 1548 | 1573 | 1870 | 2149 |
| Abaqus AC2D4 | 590 | 1443 | 1502 | 527 (sic, likely a typo in the source) | 1786 | 1982 |

AC2D8 vs Petyt calculated: +1.6, +2.3, -0.1, -2.3, +0.5, -0.5 % (derived, mine).

### 11.3 Ansys VMR083-CA1 (NAFEMS) - Sound radiation of a pulsating sphere - PARTIAL (target table derived from the analytic formula; it reproduces every Ansys ratio)

Source: https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/ans_vm/vmr083ca1.html (Ansys MAPDL VM Part III, NAFEMS benchmarks)

Definition: "A sphere with radius R = 1 m is pulsating and radiating sound into an exterior unbounded field."; ρ = 1.225 kg/m³, c = 340 m/s, normal surface velocity v_n = 0.1 m/s; p_ref = 2 x 10^-5 N/m² (default). Harmonic analysis 20-500 Hz.

Ansys printed SPL (dB) with ratios: r = 1 m: 114.16 (20 Hz), 118.84 (40), 120.78 (60), 121.73 (80), 122.25 (100), 123.05 (200), 123.22 (300), 123.28 (400), 123.31 (500), all ratio 1.0000; r = 15 m: 90.631, 95.316, 97.252, 98.203, 98.726, 99.551, 99.703, 99.798, 99.932 with ratios 0.9999-1.0014. The page prints the analytic formula only as an image; target values **derived (mine)** from |p| = ρc·v_n·(R/r)·kR/sqrt(1+(kR)²), SPL = 20·log10(|p|/√2 / p_ref):

| r | 20 Hz | 40 | 60 | 80 | 100 | 200 | 300 | 400 | 500 |
|---|---|---|---|---|---|---|---|---|---|
| 1 m | 114.160 | 118.843 | 120.777 | 121.725 | 122.246 | 123.055 | 123.222 | 123.283 | 123.311 |
| 15 m | 90.638 | 95.322 | 97.255 | 98.203 | 98.724 | 99.533 | 99.701 | 99.761 | 99.789 |

(These reproduce every ratio printed by Ansys.)

### 11.4 Duct cut-on frequencies (COMSOL "Duct with Right-Angled Bend") - PARTIAL

Source: https://doc.comsol.com/6.4/doc/com.comsol.help.models.aco.duct_right_angled_bend/duct_right_angled_bend.html

Definition: "W | 30[cm] | 0.3 m | Waveguide width", "H | 20[cm] | 0.2 m | Waveguide height", "L | 120[cm] | 1.2 m | Waveguide length". Cut-off frequencies: "(1,0) | 572.0 Hz", "(0,1) | 858.0 Hz", "(1,1) | 1031.2 Hz", "(2,0) | 1144.0 Hz". Gap: speed of sound of COMSOL's built-in air not printed (NOT CONFIRMED); the values match c = 343.2 m/s (derived, mine).

### 11.5 Also found (brief)
- Ansys VM157 "3D Acoustic Modal Analysis with Temperature Change" (T-burner, "R = 1.5 inches L = 9 inches"): hot/cold amplitude ratio target 0.450, Ansys 0.447 (1.007). https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM157.html
- Ansys VM297 "Acoustic Propagation with Mean Flow in a Muffler": peak resonance target 3000.0 Hz read off a reference figure, Ansys 2950.0 (0.98). Weak target. https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM297.html
- Ansys VMR083-CA2 (cylinder radiation): only normalised ratios vs NAFEMS results; not usable as a target.

---

## Appendix A. Sources tried that could not be read

- help.solidworks.com (SOLIDWORKS Simulation "Verification Problems" and "NAFEMS Benchmarks", e.g. /2025/English/simconntutorial/c_nafems_introduction.htm and r_elliptic_membrane_pressure.htm): pages return only the help shell ("Error") to WebFetch, and the topic body did not render in a Chrome tab either. No SOLIDWORKS numbers are used in this file.
- Siemens NX Nastran / Simcenter Nastran verification manual: not publicly reachable (only a Scribd copy surfaced; not opened).
- Autodesk Inventor Nastran 2022 Verification Manual PDF (autodesk.com): HTTP 403.
- abaqus-docs.mit.edu (HTTP 410) and docs.software.vt.edu (HTTP 403); the uclouvain and colorado mirrors were used instead.
- COMSOL .pdf model documents come back as compressed binary through WebFetch; the HTML versions on doc.comsol.com were used (or the PDF text was extracted locally).
- K&J Magnetics (kjmagnetics.com): HTTP 403 on every page; the supermagnete FAQ was used for the magnet formulas.
- Wilkins & Guinan (1973) copper Taylor data and the Lacy 2008 per-code Taylor numbers (figures only): not available as text.
- Compumag TEAM 20 measured values (Takahashi et al., COMPEL 1995): not opened.
- COMSOL 3.5a "flow past a cylinder" Re = 20 tutorial (Scribd only), MOOSE NAFEMS T3 page (403), PTC Creo verification page (404), Ansys VMFL027 numeric reattachment (plots only), old thermal Ansys VM193 (now an XFEM case in v261; old pages 404).
- Moved hosts: featflow.de -> https://wwwold.mathematik.tu-dortmund.de/~featflow/ ; turbmodels.larc.nasa.gov -> https://tmbwg.github.io/turbmodels/ ; the OpenRadioss GitHub organisation lists no repositories (OpenCourant fork used).

## Appendix B. Derived checks (mine)

All "derived" values above are closed-form or fine-grid consistency checks computed from the quoted inputs; they are not targets. Checks I ran myself on 2026-12-10:
- 5.3 large-deflection elastica (inextensible Euler-Bernoulli, tip-load integral form, scipy quad + brentq): PL²/EI = 2.0 -> tip angle 44.79 deg, y/L = 0.49346, (L − x)/L = 0.16064.
- 4.1 NAFEMS T3: Crank-Nicolson, 1001 nodes, Δt = 5 ms -> T(0.08 m, 32 s) = 36.603 °C.
- 4.2 NAFEMS T4: vertex-centred finite volumes, h = 10 / 5 / 2.5 mm -> T(0.6, 0.2) = 18.2572 / 18.2546 / 18.2540 °C.
- 9.1 magnet formulas (Br = 1.29 T): cylinder R 5, D 10 mm -> 0.57691 T (z = 0), 0.15582 T (z = 5 mm); block 10 mm cube -> 0.56232 T (z -> 0+), 0.17387 T (z = 5 mm).
- 9.2 VM169: μr = 5.305, B = 0.73873 T, H_gap = 587,861 A/m, H_magnet = 39,191 A/m.
- 10.1 VM49 line-charge sum: V(0°) = 105.046 V, V(81°) = -99.905 V.
- 10.5 VM117 nodal solve: V2 = 28.000 V, V3 = 19.000 V.
- 10.6 two-sphere capacitance series (60 terms): C11 = 13.761 pF, C22 = 38.633 pF, C12 = -8.363 pF.
- 11.1 room modes: (1,0,1) = 74.35 Hz, (1,1,1) = 85.82 Hz, (3,0,0) = 102.9 Hz with c = 343 m/s.
- 11.3 pulsating sphere SPL: 114.160 / 122.246 / 123.311 dB at r = 1 m and 90.638 / 98.724 / 99.789 dB at r = 15 m (20 / 100 / 500 Hz).
Other "derived" values were computed by the research passes and are labelled as such in their sections.

### Filled rectangular cavity (tests/bench_em.py E2 / E3) - read 2026-12-13
Source: https://en.wikipedia.org/wiki/Microwave_cavity (section on rectangular cavities), Equation 1, verbatim:
f_mnl = c / (2 pi sqrt(mu_r epsilon_r)) k_mnl = c / (2 sqrt(mu_r epsilon_r)) sqrt((m/a)^2 + (n/b)^2 + (l/d)^2),
"where k_mnl is the wavenumber, with m, n, l being the mode numbers and a, b, d being the corresponding dimensions";
c is the speed of light in vacuum, mu_r and epsilon_r the relative permeability and permittivity of the filling.
Use: the E1 vacuum frequencies divided by sqrt(mu_r eps_r) (E2 eps_r 4: half; E3 eps_r 80: / 8.944).
