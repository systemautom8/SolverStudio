# Connectors and submodelling (research, source-checked)

Compiled 2026-12-25 for the open items F1 (bolts with preload, pins, springs, spot welds and bearings between CAD parts) and F5 (submodelling) of docs/PLAN_2026-12-24.md.

**Rules used in this file** (same as docs/research_closeout_structural.md)
- Every number, formula and claim was read from the source whose URL stands next to it, opened on 2026-12-24 or 2026-12-25. PDFs were read with pdftotext / PyMuPDF; tables and equations that a source prints only as pictures were opened as pictures. Values read from a chart are marked "(chart)".
- Text in "double quotes" is quoted as the source writes it, also where the source is in French.
- Values I computed myself are marked **(my calc)**; the formula stands next to them or in Appendix B. Conclusions that no source states are marked **(my reading)**. Input text for a solver that nobody has run yet is marked **(proposal, not run)**.
- Anything that could not be confirmed from an opened source is marked **NOT CONFIRMED**.
- Only public pages and free documents were used. No web archives, caches or user-agent tricks were used, and no licensed standard or paywalled paper was downloaded. VDI 2230 itself is licensed and was not opened; it appears here only as free sources quote it. Sources that could not be read are listed in Appendix A.
- No solver of the program, no mesh generator and no test was run for this file, only calculations of a few seconds in Python. One of them is a small finite-element routine of my own in plain numpy, written to check references (Appendix B). It showed that one published reference cannot be used (S4).

**In short**
- A bolt connector is an elastic shank between two patches of surface (under the head, and under the nut or in the thread). The preload acts first and alone, as a force. Then the length of the bolt is locked. Only then does the working load act (section 3). If the preload stays on as a force, the bolt force can never change: the joint of section 3.2 then opens at 20,000 N instead of 22,567 N.
- CalculiX has no averaging coupling that can carry the end of a bolt shank, and its rigid couplings have open bugs (sections 4.1 and 4.2). Two routes are open: a solid bolt with `*PRE-TENSION SECTION`, and a connector written as our own `*EQUATION`s with `SPRINGA` elements.
- Solver pairs: CalculiX and scikit-fem for connectors without contact, CalculiX and Kratos on two different meshes for preloaded joints with contact. Code_Aster is the best second code for both as soon as it is in the program (section 4.8).
- In a published test the hand formulas give the bolt three to six times more of the working load than was measured (section 5.5). They are a check of the order of size, not a reference.
- Submodelling: take the parent's displacements to the cut with the parent's own shape functions and with all the digits the solver gives (not from CalculiX's 6-digit .frd file), and run two complete chains (parent and submodel both in CalculiX, both in scikit-fem). Accept the result only if the stress along the cut agrees with the parent within 3 % and a second cut 1.5 times further away changes the peak by 1 % or less (section 11).
- The decisions, the pass limits fixed now, the inputs and the refusals are in Part C (sections 13 to 17).

---

# Part A. Connectors

## 1. What SOLIDWORKS Simulation asks for and what it returns

**Sources** (public web help)
- Bolt: https://help.solidworks.com/2025/english/SolidWorks/cworks/r_connector_bolt.htm ; formulation https://help.solidworks.com/2025/english/SolidWorks/cworks/c_Bolt_Connectors_Formulation.htm ; preload https://help.solidworks.com/2025/english/SolidWorks/cworks/r_Bolt_Connector_PreLoad.htm ; distributed coupling https://help.solidworks.com/2026/english/SolidWorks/cworks/c_distributed_coupling_bolts.htm
- Friction factor https://help.solidworks.com/2026/english/SolidWorks/cworks/r_Friction_Factor_Coefficient.htm ; tensile stress area https://help.solidworks.com/2026/english/SolidWorks/cworks/r_Tensile_Stress_Area_Bolt.htm
- Pin: https://help.solidworks.com/2026/english/SolidWorks/cworks/r_Connector_-_Pin.htm ; behaviour https://help.solidworks.com/2026/english/SolidWorks/cworks/c_Modeling_Pin_Behavior.htm ; stiffness https://help.solidworks.com/2026/english/SolidWorks/cworks/c_Defining_Stiffness_Pins.htm
- Spring: https://help.solidworks.com/2026/english/SolidWorks/cworks/r_Connector_-_Spring.htm ; general spring https://help.solidworks.com/2026/english/SolidWorks/cworks/c_Connectors_General_Springs.htm
- Bearing: https://help.solidworks.com/2025/english/SolidWorks/cworks/r_Connector_-_Bearing.htm ; use https://help.solidworks.com/2026/english/SolidWorks/cworks/c_using_bearing_connections.htm ; displacements https://help.solidworks.com/2026/english/SolidWorks/cworks/c_Bearing_Displacements_Due_to_Stiffness.htm
- Spot weld: https://help.solidworks.com/2026/english/SolidWorks/cworks/r_Connector_-_Spot_Welds.htm
- Results: https://help.solidworks.com/2026/english/SolidWorks/cworks/HIDD_Result_Force_Connector_Force.htm ; bolt check https://help.solidworks.com/2026/english/SolidWorks/cworks/c_Pin_Bolt_Safety_Check.htm ; pin check https://help.solidworks.com/2020/english/SolidWorks/cworks/c_pin_connector_safety_check.htm

### 1.1 Bolt

| What | SOLIDWORKS help |
|---|---|
| Kinds | "Standard or Counterbore with Nut" (circular edge of the head hole and of the nut hole), "Countersink with Nut" (conical face and nut edge), "Standard or Counterbore Screw" and "Countersink Screw" (head edge or cone, and "Thread Face(s)"), "Foundation Bolt" (nut edge and a target plane that stands for a virtual wall). Stacks of solids, shells and sheet metal may be mixed. |
| Sizes | Nominal shank diameter; head and nut diameter: "the program multiplies the shank diameter by a factor of 1.5". A washer is not mentioned in any connector page read. |
| Tie to the parts | Distributed: "allows the faces attached to bolt connectors to deform", but "Distributed coupling is available for linear static studies only." Rigid: "applies rigid bar elements to connect the head and nut imprint areas with the beam element that represents the bolt shank" and "produces stress hot spot areas inside the head and nut regions of the connected components". |
| Model inside | "a beam element to represent the bolt shank"; "The beam element has no resistance to torque because the axial rotational degree of freedom is released."; the shank "is tension-resistant only". The head or nut diameter is imprinted on the faces. |
| Material | Alloy steel by default, or own Young's modulus, Poisson's ratio and thermal expansion, or a library material; the mass is optional. |
| Preload | An axial force, or a torque with a friction factor K: "F = T/(K*D)" with a nut, "F = T/(K*D*1.2)" without. "If the bolt condition is unknown, K = 0.20 is recommended." |
| Strength | Tensile stress area, known or "At = 0.7854 * [Dn- (0.9382 / n)] ^2" (n = threads per length); bolt strength; safety factor. |
| Extras | Symmetrical bolt (enter the full preload; the listed forces are 1/2 or 1/4), bolt series, tight fit ("A cylindrical face set to Tight Fit is rigid and deforms with the bolt shank as a rigid body."). |
| Stated limits | "It provides accurate results when the bolts are under tension. In loading scenarios where the bolts are under compressive loads, the axial forces of bolt connectors may not be accurate."; "Available for static and nonlinear studies."; "it is recommended to maintain the ratio of the modulus of elasticity of the attached components, Ec, over the modulus of elasticity of the bolt, Eb, as Ec / Eb > 0.5" (preload page). |

### 1.2 Pin, spring, bearing, spot weld

| Connector | What the user picks and enters | What the help says about the model and the results |
|---|---|---|
| Pin | Coaxial cylindrical faces or circular shell edges, at most 10; "With retaining ring (No translation)", "With key (No rotation)"; rigid or distributed; axial and rotational stiffness, mass, strength | "represents internally a pin connector as a beam with a specified axial or rotational stiffness. Each end node of the beam is located at the centroid of the connected cylindrical face (or shell edge)." "K = AE/L", "K = JG/L". Results: axial force, shear force, bending moment and torque per joint. "Stress hot spots decrease gradually with distance, until they disappear in regions about one diameter away from the cylindrical faces." |
| Spring | Two parallel planar faces, two concentric cylindrical faces, or two points; tension and compression, compression only, or tension only; stiffness in total or per area: normal (radial) and tangential, between two points also rotational; preload force. The general spring takes up to six stiffnesses between two reference nodes. | "Springs are introduced in the common area of projection of the faces"; "If there is no common area, the software cannot create the spring." |
| Bearing | Split cylindrical faces of the shaft and cylindrical or spherical faces of the housing; lateral, axial and tilt stiffness, torsional stiffness if wanted; rigid, distributed or spring type; "Stabilize shaft rotation" | "A bearing connection does not consider the actual bearing geometry."; "K(total lateral) = 0.5 * k(radial / unit area) * Area"; "To recreate the Allow Self-alignment option, which was available in releases before 2024, set the Tilt stiffness to zero."; the results "are shear force, axial force, and bending moment. Torque moment is not a valid result"; "You must probe stress results far away from the connector to avoid capturing any stress concentration effects."; displacement of a shaft on two bearings "dy = Fv / (2 KR)" |
| Spot weld | A face of the first sheet, a face of the second (it "must belong to a different body"), vertices or reference points, a diameter ("The maximum diameter is 12.5 mm.") | "Internally, the program places a cylindrical spot weld connector of diameter D and height 0.5(t1+t2) between the meshed surfaces at the specified location."; "0.5 (t1+t2) < D < (t1+t2)"; "the thickness ratio should not exceed 3"; "Define a Contact interaction between the two faces for proper modeling." |

### 1.3 Results and safety check

"You can list axial and shear forces, bending moments, and torque for each connector"; "The preload (if applied) is included in these results." A bolt passes if its computed factor SF is larger than the user's (c_Pin_Bolt_Safety_Check.htm):

| Term | Formula in the help |
|---|---|
| Axial ratio Ra | the larger of "SF * F / (At * S)" and "Pre-load / (At * S)" |
| Bending ratio Rb | "SF * D * M / (2 * S * I)" with "I =0.25*π*r^4" |
| Shear ratio Rs | "SF * V / (0.5 * At * S)", the 0.5 "to account for the material shear strength" |
| Condition | "(Ra + Rb)^2 + Rs ^3 <=1", solved for SF once with each value of Ra; "Only the positive roots or the SF are considered." |

- F, V, M are the computed axial force, shear force and bending moment, S the strength value, D the "Nominal shank diameter". Whether the radius r in I is the nominal one or that of the stress area is not stated: **NOT CONFIRMED**.
- Pins (2020 page): allowable axial load = strength x stress area; shear 0.5 of that; bending 2 x strength x (I/d) with I = pi d^4/64; combined factor from FSc^2 (Ra+Rb)^2 + FSc^3 Rs^3 - 1 = 0; the lowest of the four factors counts.
- Another definition: Sandia, after NASA and Bickford, writes "part of the load on the joint (the preload and resulting clamping forces) should NOT be scaled by the applied loads to account for the factors of safety, they are fixed", uses preload + factor x load share for R_T, and checks R_T^2 + R_S^3 <= 1 (https://www.osti.gov/servlets/purl/929124 , section 11). SOLIDWORKS multiplies the whole bolt force, preload included. The two factors differ for the same bolt, so the window must name the rule it uses (my reading).
- Unit-test values for the formula (my calc): M10 x 1.5, At = 0.7854 (10 - 0.9382 x 1.5)^2 = 57.990 mm2, S = 640 MPa, preload 24,000 N, F = 25,000 N, V = 3,000 N, M = 10,000 N mm. With D = 2r = 10 mm: SF = 1.1965. With D = 2r = 8.5927 mm, the diameter of the stress area: SF = 1.0788. The second is the safe choice; the window should say which one is used.

---

## 2. Mechanical model

### 2.1 Tying a shank end to a patch of surface

Notation: node i of the patch at r_i from the reference point, weight w_i, displacement u_i; reference motion d = (U, theta); S_i = [1, -(r_i x)], so that a rigid motion gives u_i = S_i d.

| Tie | Relation | Effect | Names |
|---|---|---|---|
| Rigid | u_i = S_i d for every node | the patch cannot deform | RBE2, `*KINEMATIC`, LIAISON_SOLIDE |
| Distributed | d = (S^T W S)^-1 S^T W u | the patch deforms; d is its weighted mean motion | RBE3, `*DISTRIBUTING`, LIAISON_RBE3 |

- The distributed relation is the one Code_Aster documents (r3.03.08, https://codeaster.gitlab.io/doc/docaster/manuals/man_r/r3/r3.03.08/index.html ). It adds there: "Contrairement au cas de la liaison solide, les nœuds esclaves d'une relation type RBE3 peuvent continuer d'avoir des mouvements relatifs."
- Force on the patch: if the shank pushes with f (three forces, three moments) at the reference point, the nodes receive C^T f with C = (S^T W S)^-1 S^T W. These nodal forces have exactly the resultant f, and a rigid motion of the patch gives back d. Both were checked with 40 random nodes to 4e-16 (my calc). They are two cheap self-tests for every connector that is built.
- Six relations tie a beam to a solid: "A connection between a 3D solid part and a beam part requires six linear relationships." (u4.44.01, English translation https://docaster-en-codeaster-doc-4113bb35b8213385c636b94f1536856d7f617.gitlab.io/manuals/man_u/u4/u4.44.01/index.html ).
- Nodes on one straight line do not define the rotation about that line: S^T S then has rank 5 of 6 (my calc). Code_Aster and CalculiX warn about the same case. Such a patch must be refused.
- Weights: use area, not a count of nodes. On a flat 6-node triangle the integral of each shape function is 0 for a corner and one third of the area for a mid-side node (my calc). Equal weights per node would make the result depend on the mesh.

### 2.2 The shank as six numbers

A shank, a pin, a bearing and a general spring are all the same object: six scalar stiffnesses between the mean motions of patch A and patch B. For a straight shank of length L along local x, with phi = 12 E I / (kappa G A L^2) and for a round section kappa = 6(1 + nu)/(7 + 6 nu) (Cowper's formula as given at https://en.wikipedia.org/wiki/Timoshenko%E2%80%93Ehrenfest_beam_theory ; Abaqus uses 0.89, https://ceae-server.colorado.edu/v2016/books/usb/pt06ch29s03alm08.html ):

| Deformation | Definition | Stiffness |
|---|---|---|
| Elongation e | U_x,B - U_x,A | E A / L, or 1 / (bolt compliance of section 5.3) |
| Twist | theta_x,B - theta_x,A | G J / L; 0 for a bolt |
| Bending about z | theta_z,B - theta_z,A | E I / L |
| Bending with shear | (theta_z,A + theta_z,B)/2 - (U_y,B - U_y,A)/L | 12 E I / (L (1 + phi)) |
| The same two about y | signs as in a right-handed frame | same |

- These six terms give back the 12 x 12 matrix of a Timoshenko beam to rounding (my calc, largest difference 1e-17 of the largest entry).
- Added to a finite-element matrix K, the connector is K + (Q C)^T k (Q C), with Q the table above and k the diagonal of the stiffnesses. On a random 240-unknown system this gives the same displacements as a model with explicit reference nodes to 2e-15 (my calc).
- Releases are zeros: bolt (twist), pin without a ring (elongation), pin without a key (twist), self-aligning bearing (both tilts).
- For springs and bearings with a stiffness per direction the two reference points must coincide. Otherwise a transverse force F makes an unbalanced moment F times the distance (my reading).

### 2.3 How detailed the bolt is

VDI 2230 Part 2 sorts finite-element bolts into four classes, as quoted by a free CERN thesis (J. Apeland, 2018, https://repository.cern/records/ksvg1-h0856/files/CERN-THESIS-2018-006.pdf ): class II "Bolt is represented by a beam", class III "Bolt is represented by a volume body", class IV "Bolt is fully modelled and include threads, preload, and contact on all surfaces". Its remarks:
- "Class I and IV are not suitable for simulations with preload, and for verification of joint performance."
- "Setting up a Class II model is more simple than a Class III model, but it can give a more stiff bolt representation than Class III."
- "using MPC joints to attach the line-element, artificial stiffness is often introduced. If the bolt properties are defined from the analytic axial and bending resilience, this can be partially avoided." That is what the six numbers of section 2.2 allow.
- "artificial high pressures are present close to where the MPCs are connected"
- "Joint slip due to low clamping pressure is challenging to identify, as both ends of the beam are fixed to the components."

Sandia compared modelling methods (SAND2020-13563C, https://www.osti.gov/servlets/purl/1835507 ): "if stresses of the parts being connected are of interest, then we recommend the use of the Ring Method for modeling the joint. If the structural integrity of the fastener is of interest, then we recommend the Spring Method."

Consequence (my reading): the connector (class II) is the feature, the solid bolt (class III) is its reference in the benchmarks. The stress within one bolt diameter around the patches must not enter the reported maximum.

---

## 3. Preload first, then locked, then the working load

### 3.1 How the codes do it

| Code | First stage | Second stage |
|---|---|---|
| SOLIDWORKS (r_Bolt_Connector_PreLoad.htm) | "For the first analysis run, the program applies the user-defined preload value to prestress the bolt connectors. All other types of loads are suppressed." | "The program runs the analysis once again with all the loads and the internally adjusted preload value for each bolt connector." |
| Ansys Mechanical, https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/wb_sim/ds_Pretension.html | load or adjustment | "Lock. Fixes all displacements. You can set this state for any step except the first step." |
| Ansys MAPDL, https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_bas/Hlp_G_BAS2_9.html | "In the first load step, apply a force or displacement to node K." | "The force "locks" on the second load step, allowing you to add additional loads. The effect of the initial load is preserved as a displacement after it is locked." |
| Abaqus, https://ceae-server.colorado.edu/v2016/books/usb/pt07ch34s05aus129.html | concentrated load on the pre-tension node | "a boundary condition fixing the degrees of freedom at their current values at the start of the step"; "If the initial adjustment of a section is not maintained, the force in the fastener will remain constant." |
| CalculiX 2.24, http://www.dhondt.de/ccx_2.24.pdf sections 7.106 and 7.4 | `*CLOAD` on degree of freedom 1 of the reference node | `*BOUNDARY, FIXED` on it: "The FIXED parameter freezes the deformation from the previous step, or, if there is no previous step, sets it to zero." |
| Code_Aster SSNV228, https://codeaster.gitlab.io/doc/docaster/manuals/man_v/v6/v6.04.228/index.html | relative displacement between nut and stud, or an initial strain (PRE_EPSI) | a length from the start, but tuned "jusqu’à atteindre l’effort de serrage recherché" |
| NASA test and analysis of a bolted flange, https://ntrs.nasa.gov/api/citations/20080015659/downloads/20080015659.pdf | "The first stage was to increase the bolt preload axial force from zero to a specified value" | "The second stage, starting from the preload bolt joint state, was to apply a tensile end displacement incrementally." |

In nonlinear studies SOLIDWORKS states the lock as a formula (same page, option "Keep Bolt Prestress"): the length at zero stress is L0 = Lf/(1 + P/(A E)), with Lf the length of the bolt after the parts have settled under the preload P, and the force in every later step is A E (L - L0)/L0. Without the option L0 comes from the undeformed length, and the final stress "differs from the user defined preload stress".

CalculiX users say the same (https://calculix.discourse.group/t/pretension-shear-tensile-resistance/2091 ): "it should be done in two steps - one with preload and the second one with pre-tension frozen (*BOUNDARY, FIXED) and actual load applied".

There are three ways to enter a preload, and they are not equal:

| Entry | What stays constant | What has to be done |
|---|---|---|
| Force | the bolt force | lock the length before the working load |
| Length (adjustment) | the shortening of the bolt | nothing more; the bolt force follows the load as in reality |
| Initial strain, initial stress or cooling (Kratos `TRUSS_PRESTRESS_PK2`, Elmer Strain Load, Code_Aster PRE_EPSI) | also a length, but the parts give way while the bolt pulls | correct the value until the wanted preload is reached. In the joint below an initial stress worth 20,000 N leaves 17,725 N in the bolt (my calc) |

### 3.2 A joint that can be solved by hand

One bolt (d = 10 mm) through a sleeve of two equal rings (outer diameter 30, bore 11, together 40 mm long), E = 210,000 MPa everywhere, Poisson's ratio 0, head and nut covering the whole end faces and staying plane. Preload 20,000 N; the working load P acts at the head and the nut (my calc):
- k_b = E A_b / L = 412,334.0 N/mm, k_m = E A_m / L = 3,212,082.1 N/mm, load factor C = k_b/(k_b + k_m) = 0.1137656
- separation at P = F_i / (1 - C) = **22,567.39 N**

| P (N) | bolt force, length locked | clamp force, length locked | bolt force if the preload stays on as a force |
|---|---|---|---|
| 0 | 20,000 | 20,000 | 20,000 |
| 10,000 | **21,137.66** | 11,137.66 | 20,000 |
| 20,000 | **22,275.31** | 2,275.31 | 20,000, and the rings separate |
| 30,000 | **30,000** | 0, gap 0.0180257 mm | no equilibrium |

The last column is what a run without locking returns. It looks reasonable at low load, which is why the test must check it. The CalculiX forum describes the same: left as a force the bolt gives way when the external load reaches the preload, and "Preload by force can't capture post separation behavior. Convergence fails in ccx." (https://calculix.discourse.group/t/bolted-connections/2548 ).

### 3.3 Several bolts

Tightening one bolt unloads its neighbours. If all bolts are force-controlled in the first stage, all of them reach their requested preload together. In a linear model the same result follows from superposition: solve once per bolt for a unit shortening, collect the bolt forces in a matrix H, solve H s = F_requested - F_other, and keep the shortenings s for the working load (my reading; SOLIDWORKS reaches its adjusted values with two runs, section 1.1). A real tightening sequence leaves less preload in the bolts tightened first; that is not modelled and must be said in the window.

---

## 4. Building it in each solver

### 4.1 CalculiX 2.24: what the cards can do

Manual: http://www.dhondt.de/ccx_2.24.pdf . Source: https://github.com/Dhondtguido/CalculiX (src folder).

| Card (manual section) | What it does | Fit for a connector |
|---|---|---|
| `*PRE-TENSION SECTION`, SURFACE (7.106) | Splits a meshed bolt at a surface of element faces and joins the two sides by "a linear multiple point constraint", "expressing that the mean force is the force specified by the user (or similarly, the mean differential displacement is the one specified by the user)". The surface must not contain edges or corners of elements that have no face in it, and must not be "adjacent to quadratic elements the faces of which belong to a contact surface". | **Yes, for a solid bolt** (class III). The bolt body needs a flat cut across the shank in the mesh. |
| the same with ELEMENT = one B31 | "The beam element itself is deleted"; it only marks two nodes. pretensionsections.f switches the element off. | Only with an elastic shank of our own in series. A locked section without one is a rigid link, and a rigid bolt takes the whole working load (C = 1) (my reading). |
| `*COUPLING` + `*DISTRIBUTING` (7.27, 7.41) | Spreads a force or moment. "No kinematic relations are created between the reference node and the coupling surface"; "the displacements at the reference node remain zero throughout the calculation". | **No.** The reference node has no motion that a shank could follow. Good for remote loads only. |
| `*COUPLING` + `*KINEMATIC` (7.80) | Rigid tie with real motion of the reference node. "the corresponding selection of RF on the *NODE PRINT card does not work for the reference node" | Rigid patches only; open bugs in section 4.2. Whether such a node can carry the rotation of a beam end is **NOT CONFIRMED**: a user writes "rotational transmit to surface set is lost if i can remember" (https://calculix.discourse.group/t/2586 ). |
| `*DISTRIBUTING COUPLING` with a DCOUP3D node (7.42) | One equation per direction for the weighted mean translation; no rotation (that needs MEANROT, 8.7.1). "This leads to a large, fully populated submatrix"; "it is recommended not to include more than maybe 50 nodes" | Possible, but node lists have to be thinned, and the first node of each list becomes dependent. |
| `*RIGID BODY` (7.112) | Six degrees of freedom, enforced by nonlinear constraints; the rotations sit on a separate ROT NODE. Nodes of beams and shells are not allowed in it. | Rigid patches only; the shank cannot be a beam element. |
| `*MPC` BEAM, PLANE, STRAIGHT (7.91) | BEAM: "exactly two nodes the distance between which is kept constant". The card "automatically triggers the NLGEOM parameter". | A rigid bar between two nodes; no stiffness, no force output. |
| SPRING1, SPRING2 (6.2.40, 6.2.41) | To ground, or between two nodes, along a global direction 1 to 3 | **Not in linear steps** (issue 313 below). |
| SPRINGA (6.2.42) | Between two nodes, along their connecting line; may follow a force-elongation table | **Yes**, as the scalar stiffness in the recipe of section 4.3. |
| GAPUNI (6.2.38, `*GAP` 7.65) | One-way stop in a fixed direction, default stiffness 10^12, a small tensile force 10^-3 | Compression-only stops; not for bolts. |
| `*EQUATION` (6.7) | Any linear relation between displacements; the first term becomes dependent | **Yes**: it can write C of section 2.1 exactly. |

Test decks shipped with CalculiX show the pre-tension cards: pret1 to pret4 (pret3 is the beam variant with two `*DISTRIBUTING COUPLING` rims and `*EQUATION`s), https://github.com/Dhondtguido/CalculiX/tree/master/test .

Meshing remark of the manual (6.2.6) that matters for contact studies on linear tetrahedra: C3D4 "is not suited for structural calculations unless a lot of them are used (the element is too stiff)".

### 4.2 CalculiX: open bugs to steer around

All are open on 2026-12-25 at https://github.com/Dhondtguido/CalculiX/issues/ (number appended). Most carry the note "the issue is confirmed (with the official build of ccx 2.23 on Windows)". Whether version 2.24 changed any of them is **NOT CONFIRMED**, except 248, which was reproduced on 2.24.

| Issue | What goes wrong, without any message unless stated | What we do |
|---|---|---|
| 313 | Linear `*STATIC`: forces of SPRING1 / SPRING2 caused by a nonzero prescribed displacement are left out. The second example in the issue is exactly a spring on the dependent side of an `*EQUATION` with a prescribed node, that is, a locked bolt. SPRINGA and NLGEOM steps are right. | Use SPRINGA only. |
| 335 | A nonlinear spring in a step without NLGEOM is solved once with its first slope (55 N against a load of 60 N) | Tables only in iterated steps. |
| topic 4349 | Nonlinear SPRING1 / SPRING2: "the spring force is right but the tangent stiffness is wrong" (https://calculix.discourse.group/t/4349 ) | Use SPRINGA only. |
| 342 | SPRING1 / SPRING2 accept degrees of freedom 4 to 6; the rotational spring then has no stiffness | Put rotations on helper nodes, degrees of freedom 1 to 3. |
| 337 | An `*EQUATION` on degree of freedom 4 to 6 of a beam or shell node without a knot is disconnected | No beams in connectors. |
| 281 | Two `*KINEMATIC` couplings on one reference node turn independently; a moment reaches only one | One coupling per reference node. |
| 290 | `*KINEMATIC` with one degree of freedom and no orientation stops with an equation-solver error | Do not use. |
| 230 | `*RIGID BODY` on nodes in one line: no error, wrong displacements | Refuse patches whose nodes lie on a line. |
| 310, 311 | Iterated steps without NLGEOM use finite rotations in rigid, kinematic and mean-rotation constraints; `*EQUATION` on a rigid-body member is not satisfied after large rotation | Own linear equations; refuse large rotation (section 16). |
| 312, 332, 333, 338 | `*TRANSFORM` at coupling nodes and `*BOUNDARY, OP=NEW` in the same model: rotations ignored, equations dropped, or a stop | No `*TRANSFORM` and no OP=NEW in decks with connectors. |
| 212 | An `*EQUATION` that names one degree of freedom twice is assembled wrongly | Add the coefficients of repeated nodes first. |
| 248 | RF leaves out constraint forces at supports that belong to an element | Read connector forces from the connector, and check the balance with `*SECTION PRINT`. |
| 226, 233 | `*FREQUENCY` / `*BUCKLE` after a nonlinear step, and `*DYNAMIC` with `*KINEMATIC` or MEANROT: wrong or no motion | Connectors only in static studies at first. |
| 359 | `*FRICTION` without a stick slope acts as if there were no friction | Always write the stick slope. |
| 330 | `*SUBMODEL` without INPUT= crashes | Part B, bench use only. |

Closed: 147 (wrong reaction force at the reference node of a pre-tension section, closed 2026-02-03), 178, 344. The change log of the source (https://github.com/Dhondtguido/CalculiX/blob/master/LOGBOOK ) also lists a correction of 18 December 2026, later than 2.24: "corrected an error yielding wrong section forcs if a local orientation was defined". So no local orientation on section prints.

### 4.3 CalculiX: two recipes (proposal, not run)

**Solid bolt** (reference model):
```
*PRE-TENSION SECTION, SURFACE=SCUT, NODE=900001
0., 0., 1.
*STEP
*STATIC
*CLOAD
900001, 1, 20000.
*END STEP
*STEP
*STATIC
*BOUNDARY, FIXED
900001, 1, 1
*CLOAD
(working load)
*END STEP
```
No OP=NEW on any card of the second step: users report that it erases the frozen preload (forum topic 2091). Bolt force: `*SECTION PRINT` on the cut surface, compared with the reaction force of node 900001.

One question on the forum is open: Disla writes that for a bolt that is held nowhere "fixing the preload ref node is not enough and doesn't work", JuanP74 answers "I think I get the same results as before" (topic 2548). Benchmark C5 must therefore contain a bolt that is held only by its joint.

**Connector** (six scalar springs per connector). Helper node E carries the elongation, helper node S the shortening, G is a held node 1 mm from E on the negative x side, so that elongation pulls the spring:
```
*EQUATION
(number of terms)
E, 1, 1.,  S, 1, -1.,  i, 1, -c_i1,  i, 2, -c_i2,  i, 3, -c_i3, ...
*ELEMENT, TYPE=SPRINGA, ELSET=KAX
900101, G, E
*SPRING, ELSET=KAX

(axial stiffness)
```
- u_E = (sum of c u) + u_S: the elongation of the shank is the change of distance between the patches plus the shortening. The coefficients c are the first row of Q C (sections 2.1 and 2.2).
- Stage 1: `*CLOAD` on S, degree of freedom 1, value = preload. Stage 2: `*BOUNDARY, FIXED` on S. The bolt force is stiffness times u_E, read from the .dat file, so no reaction force is needed.
- The other five terms are the same without S. Zero-stiffness terms are left out.
- E is the dependent term, so the patch nodes stay free for contact pairs and ties. Hold E in y and z and G in all directions, otherwise the matrix is singular.
- Every equation couples all nodes of both patches into one dense block. Keep patches to some hundred nodes and measure the time; for more nodes thin them as the manual advises for its own coupling.

### 4.4 Kratos 10.4.4

Read from the source (https://github.com/KratosMultiphysics/Kratos , applications/StructuralMechanicsApplication) and from the names registered in the installed wheel.
- Present in the wheel: `LinearTrussElement3D2N`, `TrussElement3D2N`, `CrLinearBeamElement3D2N`, `LinearTimoshenkoBeamElement3D2N`, `SpringDamperElement3D`, `NodalConcentratedElement3D1N`, `LinearMasterSlaveConstraint`, `TRUSS_PRESTRESS_PK2`, `BEAM_PRESTRESS_PK2`.
- `LinearMasterSlaveConstraint` states its relation as "SlaveDofVector = T * MasterDofVector + ConstantVector". It can carry the same rows of Q C as section 4.3.
- linear_truss_element.cpp adds the prestress to the elastic stress: a truss with `TRUSS_PRESTRESS_PK2` is a bolt of locked length (my reading). Recipe (proposal, not run): stage 1 with the pair of forces F and no truss, note the elongation e1; stage 2 with the truss and the prestress (F - k_b e1)/A, which gives F at e1 and follows the load afterwards. Solve stage 2 once without the working load, then with it, so that friction sees the right order.
- `SpringDamperElement3D` has one stiffness per global axis, no local axes and no lever arm (my reading of spring_damper_element.cpp): only for coincident points and global directions.
- RBE2_process.py and RBE3_process.py exist on the master branch only (September and October 2026). They are not in the 10.4.4 wheel; they show the same constraint written in Python.
- Contact: the program's adapter uses the mortar method with linear tetrahedra only. The installed contact solver has a builder for models that also hold constraints: `ContactResidualBasedEliminationBuilderAndSolverWithConstraints`, chosen by builder type "elimination" with `multi_point_constraints_used` (contact_structural_mechanics_static_solver.py in the 10.4.4 wheel). Whether it converges with a connector is not known: first thing to try (section 17).

### 4.5 scikit-fem 12.0.2 and FEniCSx

- scikit-fem has `skfem.utils.mpc`: "Apply a multipoint constraint on the linear system", "The constraint is of the form `x[S] = T @ x[M] + g`." (docstring of the installed version). Simpler and independent of it: add (Q C)^T k (Q C) to the matrix and k s to the right-hand side (section 2.2).
- To make the coupling itself a second route, compute C here by integrating u and r x u over the facets of the patch, and in the CalculiX deck writer from nodal area weights. On flat patches the two must agree to rounding: a unit test that finds errors in either.
- The program's scikit-fem adapter has no mechanical contact today (only a thermal contact resistance; read in the code on 2026-12-25). It can check springs, pins, bearings and bolts between bonded parts, but not a joint that opens.
- dolfinx_mpc has "Spiders, which tie degrees of freedom to a point, rigidly (RBE2) or as a weighted average (RBE3)" (https://github.com/jorgensd/dolfinx_mpc ) but needs petsc4py. With the PETSc-free DOLFINx 0.11 of this program the matrix has to be exported and the connector added as in scikit-fem. That makes FEniCSx a possible third code for linear connectors.

### 4.6 Elmer 26.1

Manual: https://www.nic.funet.fi/pub/sci/physics/elmer/doc/ElmerModelsManual.pdf . Found: "Spring Real A given coefficient introduces a force proportional to displacement." (grounded springs on a boundary), "Strain Load Real Keyword for defining initial strains for the body", "Stress Load Real Keyword for defining initial stresses for the body", a model for node-wise springs and masses, mortar boundary conditions. A text search of the Models and Solver manuals found no rigid or averaging spider, no bolt connector and no submodel keyword. Elmer can check a solid bolt preloaded by an initial strain, or an elastic foundation. It is not a second solver for connectors.

### 4.7 Code_Aster

Official documentation, version 18: loads and ties https://codeaster.gitlab.io/doc/docaster/manuals/man_u/u4/u4.44.01/index.html , discrete elements https://codeaster.gitlab.io/doc/docaster/manuals/man_u/u4/u4.42.01/index.html , bolts as discrete elements https://codeaster.gitlab.io/doc/docaster/manuals/man_u/u2/u2.02.03/index.html , guide to beam-solid ties https://codeaster.gitlab.io/doc/docaster/manuals/man_u/u2/u2.11.01/index.html , theory of the beam-solid tie https://codeaster.gitlab.io/doc/docaster/manuals/man_r/r3/r3.03.03/index.html .

| Need | Command | Remark in the documentation |
|---|---|---|
| Beam into solid | LIAISON_ELEM, OPTION='3D_POU' | six linear relations; "The massive part must be meshed with quadratic elements"; the beam must leave the solid along the normal of the surface (r3.03.03) |
| Averaging spider | LIAISON_RBE3 (DDL_MAIT, DDL_ESCL, COEF_ESCL) | weights are free; slave nodes not on one line |
| Rigid spider | LIAISON_SOLIDE | linear for small displacements |
| Preload | PRE_EPSI with EPX on the beam | "Constant value per element of the elongation along the local axis of the beam (POU_D_E, POU_D_T, POU_D_TG)" |
| Springs, bearings | AFFE_CARA_ELEM, DISCRET, K_T_D_L / K_TR_D_L (3 or 6 terms) with REPERE LOCAL or GLOBAL | also for bolts of zero length: "Chaque boulon est représenté par un élément discret de longueur nulle et sa raideur K_TR_D_L." (u2.02.03) |

### 4.8 Which two are really independent

| Study | Solver A | Solver B | What is independent | What is still shared |
|---|---|---|---|---|
| Springs, pins, bearings, spot welds, bolts between bonded parts | CalculiX: `*EQUATION` + SPRINGA, nodal weights | scikit-fem: stiffness added to its own matrix, weights by integration | element routines, assembly, coupling route, equation solver | the formula sheet for the six stiffnesses, usually the mesh. Closed forms C1 to C4 and C9 to C13 cover the formula sheet |
| Preloaded bolts with contact | CalculiX: penalty contact, 10-node tetrahedra | Kratos: mortar contact (augmented Lagrangian), linear tetrahedra, truss with prestress | elements, contact method, mesh, preload route | the coupling coefficients. The solid bolt of section 4.3 has no spider at all and covers them (C5 to C7) |
| Either, later | CalculiX | Code_Aster: 3D_POU or RBE3, PRE_EPSI, its own contact | everything, also the coupling | nothing but the input |

Two solvers on the same coarse linear mesh are **not** enough for a bolted flange: both are too stiff in bending and agree on a wrong answer. The two meshes must differ, and one of them must be quadratic (my reading of the C3D4 remark above).

---

## 5. Bolted-joint theory from free sources

**Sources**
- Sandia SAND2008-0371 (Brown, Morrow, Durbin, Baca): https://www.osti.gov/servlets/purl/929124
- ECSS-E-HB-32-23A Rev.1 (6 February 2023): https://ecss.nl/wp-content/uploads/2023/02/ECSS-E-HB-32-23A-Rev.1%286February2023%29.pdf . Its reference 7.2 is VDI 2230 (November 2015); the cone angles below come from there.
- NASA TM-106943 (Chambers 1995): https://ntrs.nasa.gov/api/citations/19960012183/downloads/19960012183.pdf
- Machine Design: https://www.machinedesign.com/fastening-joining/article/21832454/modeling-the-effects-of-bolt-preload

### 5.1 Tightening torque

- T = K d F ("T = K * db * FP", Sandia eq. 1). ECSS eq. 6.3.11: M_app = F_V (0.16 p + 0.58 mu_th d_2 + mu_uh d_uh / 2) + M_P, with a typical split of 10 % stretching, 30 % thread friction, 50 % friction under the head, 10 % prevailing torque.
- Scatter of the preload (Sandia table 3): torque wrench +/-35 % on unlubricated, +/-30 % on cadmium-plated, +/-25 % on lubricated bolts; preload-indicating washer +/-10 %; bolt elongation or ultrasonic +/-5 %; strain gauges +/-1 %.
- Check the bolt's strength at the largest preload and the separation at the smallest (Sandia). So a torque input must show a preload range, not one number.
- Guideline for removable bolts: 75 % of the proof strength (Sandia, quoting Machinery's Handbook).

### 5.2 Joint diagram, load factor, separation

| Quantity | Formula | Source |
|---|---|---|
| Load factor | C = k_b/(k_b + k_m); as compliances delta_c/(delta_c + delta_b) | Sandia eq. 26; ECSS eq. 7.4.2 |
| Load inside the parts | C_n = n C, n = distance between the loading planes / joint thickness | NASA TM eqs. 18 and 30; ECSS eq. 7.4.6 |
| Bolt force before separation | F_b = F_i + n C F_A | NASA TM; "Fb = Fi + ΦFe for the preloaded phase and Fb = Fe for the separation phase" (Machine Design) |
| Clamp force | F_m = F_i - (1 - n C) F_A | follows |
| Separation load | F_i / (1 - n C) | from NASA TM eq. 67, P_sep = (1 - n C) P_et |
| After separation | F_b = F_A | "Once the joint separates, the flanges cannot contribute to the load carrying capability of the connection, and the bolt is left to carry all of the external loading." (NASA TM) |

- "For most joints, it is usually acceptable to assume the loading planes to be located at the midplanes of the flanges" (NASA TM), that is n = 0.5; ECSS says the same for uncritical checks.
- "once a joint is preloaded, increasing the magnitude of preload cannot make a joint stiffer" (Machine Design).
- Separation factors: 1.2 for structures, 1.4 for pressure systems (NASA TM).

### 5.3 Compliance of the bolt

ECSS eq. 7.5.5: delta_b = (1/E_b)(L_h/A_nom + L_eng/A_3 + sum of L_i/A_i) + L_n/(E_n A_nom), with substitution lengths (ECSS table 7-1): hexagon head 0.5 d, cylindrical head 0.4 d, engaged shank 0.5 d, nut 0.4 d, threaded hole 0.33 d. In words: a bolt is softer than its grip length says.

Check against published FE (Strathclyde joint, section 7, C6; my calc): E A / L with the grip of 30 mm gives 212,184 N/mm. With 0.4 d added for the head and 0.4 d for the nut it gives 181,457 N/mm. The paper's FE gives 0.18E6 N/mm. So the substitution lengths belong in the connector by default.

### 5.4 Stiffness of the clamped parts

| Formula | Text | Source |
|---|---|---|
| Cone of 30 degrees (Shigley) | k_i = pi E d tan a / ln[ (2 l tan a + D - d)(D + d) / ((2 l tan a + D + d)(D - d)) ] per layer, 1/k_m = sum 1/k_i; "typically the angle to use should be between 25 and 33 degrees and in general recommends 30 degrees" | Sandia eq. 18 |
| Wileman et al. (fit to FE, one material) | k_m = 0.78952 E d e^(0.62914 d/l) | Sandia eq. 19 |
| Durbin, Morrow, Petti (fit to FE, two materials) | k_m = E_eff d (0.9991 x_G + 0.2189 n + 0.5234), valid for d/l = 0.167 to 1.786 | Sandia eq. 23 |
| Cone of VDI 2230 as given by ECSS | tan a = 0.362 + 0.032 ln(x/2) + 0.153 ln y (nut); 0.348 + 0.013 ln x + 0.193 ln y (threaded hole); x = L_c/D_uh, y = D_avail/D_uh; compliance eq. 7.6.10 | ECSS eqs. 7.6.6 to 7.6.10 |

ECSS on what they are worth: the equations hold only "where the point of application of the external load is the outer surface of the flanges. In general, the external load is effectively applied at points located within the flanges."

### 5.5 How good are the hand formulas? FE and a test

Strathclyde, one preloaded bolt, FE and test (Williams, Anley, Nash, Gray, https://strathprints.strath.ac.uk/6209/6/strathprints006209.pdf ; details in C6):

| Quantity | Formula (my calc) | Published FE |
|---|---|---|
| Clamped parts at preload, N/mm | 1.244E6 (30 degree cone on the bore), 1.249E6 (ECSS cone), 1.174E6 (Wileman), 1.030E6 (Durbin et al.) | 0.90E6 simple model, 1.06E6 to 1.11E6 with threads |
| Clamped parts under working load, N/mm | the same formulas | 4.80E6 and 4.96E6 simple, about 7.3E6 and 11.1E6 with threads |
| Share of the working load in the bolt | 0.127 | 0.029 simple, 0.013 to 0.018 with threads (chart) |
| Measured share | | 0.020 to 0.039 (chart) |

The authors' conclusion: "it is shown that the current, conventional analytical methods substantially over-predict the proportion of the external load carried by the bolt". The reason is the changing contact between the parts, which FE with contact captures and a hand formula does not. So a hand formula may stand beside the result as information, never as the second solver.

More evidence:
- NASA flange (Knight, Phillips, Raju, link in section 3.1), 7/8 inch bolt, preload 36,500 lb: "the bolt load remains at the preload level (36,500 lb) until the joint begins to separate"; "by far, the most significant parameter affecting the bolted-joint response was the washer-bearing-surface size". So the bearing diameter must be a visible input.
- FAA report DOT/FAA/TC-20/1 on riveted and bolted lap joints with simplified fasteners (https://rosap.ntl.bts.gov/view/dot/57822 ): "although the LT may be in good agreement, other parameters such as bolt loads may not compare well". The simplified models gave the fastener 80 to 97 % of the load transfer, the detailed ones 60 to 80 %. The rest is friction.

---

## 6. The connectors as presets of the six numbers

The shapes follow section 1; the split into six numbers is mine (section 2.2). "stiff" means 1,000 times the elastic value of the shank.

| Connector | Patch A | Patch B | Elongation | Bending and shear | Twist | Preload |
|---|---|---|---|---|---|---|
| Bolt with nut | ring under the head, from the hole edge to the head diameter | ring under the nut | 1/(bolt compliance), section 5.3; tension only | E I and phi of the shank over the grip | 0 | two stages |
| Screw in a threaded part | ring under the head | cylindrical thread face, only over the engaged length | as above with the threaded-hole length 0.33 d | as above | 0 | two stages; torque formula with the factor 1.2 |
| Washer | widens the ring, section 15 | the same under a nut | its thickness belongs to the grip | | | |
| Pin, elastic | cylindrical face of one lug | face of the next lug | A E/L with a retaining ring, 0 if it may slide | E I/L and 12 E I/(L (1 + phi)) | J G/L with a key, 0 if it may turn | none |
| Pin, rigid | the same | the same | stiff, or 0 if it may slide | stiff | stiff, or 0 if it may turn | none |
| Linear spring | face or point | face or point | normal stiffness | tangential stiffness in two directions | 0 | force at the start |
| Torsion spring | cylindrical face | coaxial cylindrical face | stiff, or 0 if it may slide | stiff | given stiffness | moment at the start |
| Bearing | cylindrical face of the shaft | cylindrical face of the housing, same reference point | axial stiffness | radial stiffness in two directions; tilt stiffness, 0 if self-aligning | 0, or a small stabilising value | none |
| Spot weld between shells | shell nodes inside D on sheet 1 | the same on sheet 2 | E A/L with L = 0.5 (t1 + t2) | E I/L and 12 E I/(L (1 + phi)) | J G/L | none |

A pin through three lugs is two connectors that share the patch of the middle lug.

| Formula | Text | Source |
|---|---|---|
| Two springs in series | 1/k = 1/k_1 + 1/k_2 | Sandia (section 5), used there for the layers of a joint |
| Pin | A E / L ; J G / L, J = 2 I, I = pi r^4/4, G = E/(2(1 + nu)) | https://help.solidworks.com/2026/english/SolidWorks/cworks/c_Defining_Stiffness_Pins.htm |
| Radial stiffness k per area on a cylinder of area A that is moved sideways | K = 0.5 k A | https://help.solidworks.com/2025/english/SolidWorks/cworks/r_Connector_-_Bearing.htm ; the integral of k cos^2 over the cylinder gives the same (my calc) |
| Shaft on two bearings, load at mid-span | sinks by F/(2 K_R) as a rigid body, plus its own bending | https://help.solidworks.com/2026/english/SolidWorks/cworks/c_Bearing_Displacements_Due_to_Stiffness.htm |

**Spot weld between solid sheets** (my reading): the weld is a bonded circle of diameter D on the shared interface, the rest of the interface is in contact or free. No beam is needed if the circle is imprinted on both faces. For sheets meshed as shells the nugget is a short beam of length 0.5 (t1 + t2), tied to the shell nodes inside D by the distributed relation. Altair describes both forms (bar, weld or solid elements, with rigid or averaging ties) and the stress formulas of Rupp et al. used for fatigue: https://help.altair.com/hwsolvers/os/topics/solvers/os/analysis_spotweld_fatigue_c.htm . Nugget length there: L = (T1 + T2)/2.

A paper on weld models warns that "the current spot weld modeling practice in automotive industry under predict the maximum joint strength nearly by 50%" (https://me.buet.ac.bd/public/old/icme/icme2009/Proceedings/PDF/ICME09-AM-06.pdf ). So the connector gives forces and stiffness, not the strength of the weld.

---

## 7. Benchmarks for connectors, with numbers

The pass limits are in section 14.

### C1. Two springs in series
Definition: three blocks in a row; block 1 held, spring 1 (1,000 N/mm) to block 2, spring 2 (2,000 N/mm) to block 3, pulled with 100 N; sideways motion held. Targets (exact, my calc): mean elongation 0.100 mm and 0.050 mm, both spring forces 100 N, combined stiffness 666.667 N/mm. The elongations are differences of mean face motions, so the elasticity of the blocks does not enter.

### C2. Pin with torsion spring (SOLIDWORKS verification problem)
Source: https://help.solidworks.com/2026/english/simtutorialonline/Pin_with_Rotational_Spring.htm . K = 1,000 lb in/rad, "UY (theoretical) = (Moment/K)* Radius = (5*2/1000)*0.5= 0.005 in"; SOLIDWORKS result 5.0027e-3 in. This is the only connector in the vendor's list of static verification problems (https://help.solidworks.com/2026/english/simtutorialonline/c_simtut_problems_linear_static.htm ): no bolt, spring, bearing, spot weld or submodel is in it.

### C3. Half solid, half beam (Code_Aster SSLX200)
Source: https://codeaster.gitlab.io/doc/docaster/manuals/man_v/v3/v3.05.200/index.html . Cantilever L = 10 m, b = 3 m, h = 2 m, E = 200,000 Pa, nu = 0.3, one half solid, the other beam, joined by 3D_POU; at the free end FX = 10 N, MY = 2 N m, MZ = 3 N m.
Targets: DX = 8.3333E-5 m, DY = 1.6667E-4 m, DZ = -2.5E-4 m; SIXX at the joint (x = 5): -0.3333 N/m2 at (5, 1.5, -1) and 1.6667 N/m2 at (5, 1.5, 1). All follow from beam theory with Iy = 2 m4, Iz = 4.5 m4 (my calc).
Test note: for us the beam half is one connector of length 5 m from the end face to a free reference point. The held end must be free to contract sideways (hold x on the face, the rest at three points), otherwise the clamp disturbs the solution.

### C4. Pre-tension section of a solid bolt (Ansys VM225 and VM-WB-MECH-028)
- https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM225.html : bar 12 x 1 x 2 in, E = 30E6 psi, nu = 0.3, preload 500 lbf. Targets: stress 250.0 psi, shortening 0.00010 in; Ansys ratio 1.0.
- https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/wb_vm/wbvt_VM-WB-MECH-028.html : half cylinder L = 1 m, D = 0.05 m, both ends held, E = 2E11 Pa, nu = 0. A pre-tension of 19.635 N equals an adjustment of 1E-7 m: F L/(E A) with half the circle's area (my calc).

### C5. The joint of section 3.2: load share, lock, separation
Definition: section 3.2, once as a connector, once as a solid bolt; Poisson's ratio 0; frictionless contact between the two rings; the bolt is held by nothing but the joint; the rings are held weakly at three points.
Targets (exact, my calc): bolt force 21,137.66 N at P = 10,000 N and 22,275.31 N at 20,000 N; separation at 22,567.39 N; at 30,000 N bolt force 30,000 N and gap 0.0180257 mm; after preload alone the sleeve is 0.0062265 mm shorter and the bolt 0.0485044 mm longer.
Control run: the same deck without the lock must give 20,000 N at 10,000 N. If it gives the right value, the test does not test the lock.
With two connectors and different requested preloads, each must show its own value after stage 1.

### C6. One preloaded bolt, FE and test (Strathclyde)
Source: section 5.5. Axisymmetric (figure 4, mm): bolt shank diameter 6.35, bore radius 3.925 ("diametral bolt clearance 1.5 mm"), head radius 5.6, head height 4.04, nut height 7.26, two parts of 15 each, outer radius 22; a ring wall from radius 9 to 22 brings the total height to 60; the load enters at the inner edge (r = 9) of the wall at both ends. Bolt E = 201 GPa, parts 205 GPa, nu = 0.30. Preload 6 kN with load up to 5 kN, and 17 kN with load up to 14 kN.
Targets (chart, force ratio read to about +/-0.001): bolt force / preload at load / preload = 0.7: 1.0205 simple FE, 1.0113 FE with threads, 1.028 test. Share of the load in the bolt: 0.029 to 0.031 simple FE, 0.013 to 0.018 with threads, 0.020 to 0.039 test.
Bolt stiffness from the simple FE 0.18E6 N/mm, clamped parts 0.90E6 N/mm at preload (table 4).

### C7. M64 joint (Endeavos)
Source: https://www.endeavos.com/finite-element-analysis-of-bolted-connections-part-2/ (numbers in the pictures Part2_Formulas-4.png and Result_Charts.png of that page). Bearing diameter 100 mm, hole 67, grip 420, stress area 2,676 mm2, E = 2.1E5 MPa; mean preload 1,692.5 kN; load at the bolt head, nut fixed.
Targets: hand formula K_b = 1,338 kN/mm, K_J = 6,155.5 kN/mm, C = 0.17855, separation 2,060 kN. Bolt force at 1,200 kN: 1,906.8 kN by hand (my calc), 1,892 kN FE with threads, 1,877 kN simplified FE (chart). Load share: 0.179 by hand, 0.166 to 0.170 with threads, 0.154 to 0.159 simplified (chart, my calc). A CalculiX user reports for this joint "FEA result 2059.6KN against analytical solution 2060KN" with the length locked (forum topic 2548).
With the load on the side of the parts the bolt force stays at 1,700 kN at 1,200 kN (chart). The outer diameter of the parts is not printed, only drawn (about 340 to 350 mm): **NOT CONFIRMED**.

### C8. Blind flange with 15 bolts M16 (CERN) - information, no pass limit
Source: thesis in section 2.3, appendix C. M16x60-12.9, pitch circle 160 mm, flange 190 mm outside, 130 mm bore, clamp length 30 mm, 24 degree sector, E = 205 GPa, pressure 22 MPa, 19.5 kN per bolt. FE with a solid bolt: preload 142.5 kN gives a largest bolt force of 143.7 kN; preload 89 kN leaves a clamp force of 70.8 kN. The thickness of the cap centre and the length of the cylinder are only drawn, not given (**NOT CONFIRMED**), so no limit is set on it.

### C9. Formula sheet
- Sandia, appendix C (Shigley example 8-5): 5/8"-11 screw, 1/16" washer and 5/8" steel cover (30.0E6 psi), 5/8" cast-iron base (16.0E6 psi), At = 0.226 in2, preload 14,400 lbf, load 5,000 lbf. Targets: T = 1,800 in lbf with K = 0.2, k_b = 6.780E6 lbf/in, k_m = 1.741E7 lbf/in (cone), C = 0.28, factor against opening 4.002. Reproduced (my calc): 6.780E6, 1.7406E7, 0.2803, 4.0016. The other stiffness printed there, 1.829E7 (Durbin et al.), I could not reproduce: 1.79E7, 2 % lower, cause unknown.
- ECSS section 7.14.1: M6, flanges 2 + 3 mm aluminium (71 GPa), hole 6.5 mm, bearing diameter 10 mm, D_avail 24 mm, bolt 201 GPa. Targets: delta_b = 3.0689E-6 mm/N, tan a = 0.4516, D_lim = 12.2579 mm, delta_c = 1.1289E-6 mm/N, load factor 0.2689, with n = 0.5 0.1345. All reproduced (my calc).

### C10. Bolt pattern (MechaniCalc)
Source: https://mechanicalc.com/calculators/bolt-pattern-force-distribution/validation . Four 1/4-20 bolts (At = 0.03182 in2) at (-5, 4), (-5, -4), (5, 4), (5, -4) in; force (250, 100, 1,000) lbf at z = 5 in; moment (-250, 250, 1,000) in lbf.
Targets: axial 278.125 / 371.875 / 128.125 / 221.875 lbf, shear 38.503 / 87.063 / 67.315 / 103.096 lbf. Reproduced (my calc).
Test note: a rigid plate on four connectors, no contact, no preload. The load must act 5 in above the mid-length of the bolts, because that is where their bending moment is zero. A small frame model with real bolts 0.5 to 2 in long then gives the axial forces within 0.012 % and the shear forces within 0.33 % (my calc). The reference page (https://mechanicalc.com/reference/bolt-pattern-force-distribution ) reminds that "the forces are distributed to individual bolted joints rather than individual bolts": friction and clamping are not in it.

### C11. Shaft on two bearings
Definition (closed form, my calc): shaft d = 20 mm, L = 200 mm, E = 210,000 MPa, nu = 0.3, F = 1,000 N at mid-span, two bearings with K_R = 50,000 N/mm each, no tilt stiffness.
Targets: bending 0.1010508 + shear 0.0022231 + bearings 0.0100000 = **0.1132739 mm**; 500 N per bearing. With a tilt stiffness of 1E7 N mm/rad per bearing: **0.0846674 mm** and 9,436.3 N mm at each bearing.
Beam formulas: https://web.mst.edu/jthomas/classes/2210/formulas/mst_beam_table.pdf . A published rotor on two bearings exists as an extra (Ansys VM247, https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM247.html ), but it needs gyroscopic terms.

### C12. Pin in double shear
Definition (closed form, my calc): pin d = 20 mm, E = 210,000 MPa, nu = 0.3, outer lugs 60 mm apart (mid-plane to mid-plane), 10,000 N on the middle lug; lugs 1,000 times stiffer and held against tilting.
Targets: 5,000 N in each shear plane; moment F a/8 = 75,000 N mm at the lugs and at the middle; deflection F a^3/(192 E I) + F a/(4 kappa G A) = 0.0068209 + 0.0066693 = **0.0134903 mm**. Without a ring the axial force is 0, without a key the torque is 0.

### C13. Spot weld
Definition (closed forms, my calc, Appendix B): round sheet of radius b = 30 mm and thickness 1 mm, clamped at its rim, with a nugget of radius a = 3 mm made 1,000 times stiffer; E = 210,000 MPa, nu = 0.3.
Targets: in the plane 362,268 N/mm; across the sheet 1,374.1 N/mm (thin plate alone 1,384.5); tilt 178,743 N mm/rad (thin plate alone 182,746).
Lap coupon with one weld and equal sheets, both ends held and pulled the same way: the nugget carries the full force in shear, and the moment at its mid-height is zero by symmetry (my reading).
No free source with the elastic stiffness of a measured lap-shear coupon was found: **NOT CONFIRMED**.

---

# Part B. Submodelling

## 8. What it is, and how vendors document it

A parent model with a coarse mesh gives the displacements on a cut around a detail. A second, finer model of the region inside the cut takes them as prescribed displacements.

Why it works (my reading): a linear elastic body with the right loads inside and the right displacements on its whole cut has one solution only, that of the full model. So the submodel has two errors: that of its own mesh, and the stress that wrong displacements on the cut cause inside. The second one fades with the distance from the cut only if it carries no net force or moment. A parent with the wrong stiffness sends a wrong net force through the cut, and that does not fade (example 1.1.10 below).

| Vendor | Rule | Source |
|---|---|---|
| Ansys | "Submodeling is based on St. Venant's principle"; "It is valid only for solid elements and shell elements."; "The principle behind submodeling assumes that the cut boundaries are far enough away from the stress concentration region. You must verify that this assumption is adequately satisfied." | https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_adv/Hlp_G_ADV4UN.html |
| Ansys | "the results of the submodel are almost entirely based on interpolated degree of freedom results at the cut boundary"; "It is important that you duplicate on the submodel any other loads and boundary conditions that existed on the coarse model."; "You can do this by comparing results (stresses, magnetic flux density, etc.) along the cut boundaries with those along the corresponding locations of the coarse model." | https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_adv/Hlp_G_ADV4_2.html |
| Abaqus | "is most useful when it is necessary to obtain an accurate, detailed solution in a local region and the detailed modeling of that local region has negligible effect on the overall solution"; "There is no built-in check of this criterion in Abaqus; it is a matter of judgment on your part." | https://ceae-server.colorado.edu/v2016/books/usb/pt04ch10s02aus61.html |
| Abaqus | Nodes must lie in the parent within "a distance calculated by multiplying the average element size in the global model by 0.05"; outside, "By default, these cases result in an error message." | https://ceae-server.colorado.edu/v2016/books/usb/pt04ch10s02aus62.html |
| Abaqus, stresses on the cut | "should be used only when the node-based technique cannot provide adequate results"; "This process is generally nonconservative, resulting in a submodel traction field that is not equivalent to the global model stress field in an equilibrium sense." | https://ceae-server.colorado.edu/v2016/books/usb/pt04ch10s02aus63.html |
| SOLIDWORKS | Static or nonlinear static parent with more than one body; "The cut boundary of the submodel cannot cut through bodies."; no contact with bodies outside "that creates contact pressure across the cut boundary"; connectors cannot be shared with bodies outside; "You cannot add new fixtures or loads to the submodel."; "The boundaries of the submodel must be adequately far from stress concentration areas." | https://help.solidworks.com/2026/english/SolidWorks/cworks/c_Submodeling_studies.htm , https://help.solidworks.com/2026/english/SolidWorks/cworks/t_Creating_Submodeling_Study.htm , https://help.solidworks.com/2026/english/SolidWorks/cworks/c_St_Venants_Principle.htm |
| COMSOL | "The improvements introduced in the submodel are so small that they do not introduce significant changes in stiffness on the global level."; "As a verification, it is a good habit to always compare the stress state at the cuts where the submodel has displacements prescribed with the results in the full model." | https://doc.comsol.com/6.4/doc/com.comsol.help.models.mph.shaft_submodeling/models.mph.shaft_submodeling.pdf |
| CalculiX | "Mapping displacements or temperatures to the boundary of a submodel is usually very accurate. For stresses, the results may be unsatisfactory" | http://www.dhondt.de/ccx_2.24.pdf section 7.125 |

Cutting through a body, as Ansys, Abaqus and CalculiX allow, is more useful than the SOLIDWORKS rule, because a detail usually sits inside one body.

Two Abaqus examples show the method failing:
- Example 1.1.10 (pipe on a plate, shell parent, solid submodel, https://ceae-server.colorado.edu/v2016/books/exa/ch01s01aex10.html ): largest nodal von Mises stress 97.5 MPa in the submodel against 73.6 MPa in the full solid reference, 32 % too high (my calc). The parent was too soft: .605 mm against .512 mm at the load. With the parent driven to .513 mm the submodel gives 80.2 MPa. A wrong parent stiffness goes straight into the stress.
- Example 1.1.23 (reactor head, https://ceae-server.colorado.edu/v2016/books/exa/ch01s01aex23.html ): the agreement of the stresses on the cut, "while necessary, is not sufficient to confirm an adequate submodel solution at all locations"; "you should not rely on the submodeling analysis technique in any form for detailed stress response in areas absent from the source model".

## 9. Mapping the displacements

| Route | How | Precision |
|---|---|---|
| CalculiX `*SUBMODEL`, TYPE=NODE | "the global model is remeshed with tetrahedra" to find the element; the value is then interpolated with the shape functions of the parent element itself, also for 10-node tetrahedra (source basis.f). Input: the parent's .frd file. | .frd prints "%12.5E": 6 digits (frdvector.c) |
| the same, node outside the parent | basis.f takes the closest point; the calling routine interpolsubmodel.f does not look at the distance: no message (my reading of the source) | |
| Own mapping from the .dat file | P2 interpolation in our code, written as `*BOUNDARY` values | .dat prints 7 digits (printoutnode.f) |
| scikit-fem | `CellBasis.probes(x)`: "Return matrix which acts on a solution vector to find its values on points `x`" | double precision |
| Code_Aster | displacements of the coarse model projected on the contour of the patch: "en appliquant comme chargement sur le contour du patch les déplacements (ou efforts) issus du modèle initial" (https://codeaster.gitlab.io/doc/docaster/manuals/man_v/v3/v3.03.130/index.html ) | |

**Value at a cut node.** For a 10-node tetrahedron with straight edges the four volume coordinates L1 to L4 of the point follow from four linear equations. Corner functions are L_i (2 L_i - 1), mid-side functions 4 L_i L_j; in CalculiX nodes 5 to 10 lie on the edges 1-2, 2-3, 3-1, 1-4, 2-4, 3-4 (https://github.com/Dhondtguido/CalculiX/blob/master/src/shape10tet.f ). The displacement is the sum of function times nodal value. A quadratic field comes back to 1E-15 (my calc). The right element is the one with no negative coordinate. On a curved free surface the finer mesh lies slightly outside the parent, and no such element exists: take the one whose lowest coordinate is nearest to zero, use its functions, and apply the distance limit of section 11. Elements with curved edges need an iteration for the coordinates (my reading).

**Rounding.** Abaqus warns that "numerical roundoff in the displacement results can become significant; for example, when the global model displacement is dominated by a rigid-body motion component". In numbers (my calc): a rounding error delta in two neighbouring parent nodes makes a false stress of up to 2 E delta / h, h = edge of the parent element at the cut. For steel, h = 1 mm and displacements between 10 and 100 mm: 21 MPa from the .frd file (delta = 5E-5 mm), 2.1 MPa from the .dat file (5E-6 mm), nothing in double precision. For displacements between 0.1 and 1 mm both are 100 times smaller.

So: map in our own code from the .dat values, print the possible rounding stress, and refuse if it exceeds 0.1 % of the largest stress on the cut.

**Stresses instead of displacements** need a mapped traction that is in equilibrium. CalculiX says of mapped stresses that "equilibrium for the submodel is not satisfied" in many cases (7.125) and Abaqus says the same (table above). Not for the first version.

## 10. Where the errors come from

1. **The parent is wrong at the cut**: coarse mesh, wrong stiffness, missing load. The submodel cannot repair it.
2. **The cut is too close to the detail, or the submodel is stiffer or softer than the parent inside the cut.** "the cut boundary displacements are valid only if the refinement of the sub-model does not change the stiffness of the sub-model region significantly comparing with the stiffness of the same region of the initial global model. It is a major drawback of this approach." (Narvydas, Puodziuniene, Thorappa, Mechanika 27(6) 2021, open access, https://epubl.ktu.edu/object/elaba:114468951/114468951.pdf ).
3. **Loads, fixtures or temperatures inside the region are not repeated.**
4. **Rounding and nodes outside the parent** (section 9).
5. **The submodel's own mesh.**

How large is error 2? For a plate under tension it can be computed exactly: the submodel has a hole of radius a and is cut at radius R, the parent has no hole, or a hole of radius 0.95 a. Peak stress at the hole against the exact 3 sigma (my calc, plane stress, nu = 0.3):

| R/a | no hole in the parent, displacements on the cut | tractions on the cut | 5 % smaller hole in the parent, displacements | tractions |
|---|---|---|---|---|
| 2 | -35.9 % | +122 % | -3.4 % | +10.0 % |
| 3 | -22.5 % | +40.6 % | -2.1 % | +3.7 % |
| 4 | -14.7 % | +20.9 % | -1.4 % | +2.0 % |
| 6 | -7.4 % | +8.7 % | -0.7 % | +0.8 % |
| 10 | -2.8 % | +3.1 % | -0.3 % | +0.3 % |
| 20 | -0.7 % | +0.8 % | | |

- A small finite-element calculation of my own gives the same table within 0.1 percentage points (Appendix B).
- When the parent is too stiff at the detail, the displacement cut gives too low a peak and the traction cut too high a one; the exact value lies between. With real meshes the force-driven submodels of the KTU paper are too high as well (S2).
- The error falls with (a/R)^2. A detail that is missing in the parent needs a cut at about 12 a for 2 %. A detail that is in the parent, only coarsely meshed, can be cut at 3 to 4 a.
- Free source for the distance: "The stress concentration is small again at one diameter distance from the hole's edge, and indeed negligible at two diameters distance." (https://www.fracturemechanics.org/hole.html ), that is R = 3 a and 5 a.

## 11. Checks the program has to make

| Check | Limit | Reason |
|---|---|---|
| 1. Largest difference of the von Mises stress between submodel and parent along the cut, over the parent's largest von Mises stress on the cut | 3 % | In the family of section 10 (hole radius in the parent 0, 0.5, 0.8, 0.95 a; R/a from 2 to 10; nu = 0 and 0.3) the error at the hole is 0.55 to 0.84 times this jump (my calc). A jump of 3 % then means at most 2.5 %. That is slightly more than the program's 2 % for static stress; check 2 closes the gap. |
| 2. Second submodel with the cut 1.5 times further away: change of the peak | 1 % | In the same family (first cut at 2 to 8 a) the error left after the move is 0.83 to 1.67 times the change (my calc), so at most 1.7 %. The result of the second submodel is the one to report. |
| 3. Force and moment on each separate piece of the cut: reaction of the submodel against the parent's stress integrated over the same surface. The difference is divided by (largest von Mises stress on the cut x area of the piece), for the moment also by the size of the piece | 1 % | A load or fixture inside the region that was not repeated changes the net force. The difference is not divided by the force itself, because that is zero on a cut that runs around a detail (my reading). |
| 4. Nodes of the cut outside the parent mesh | refuse beyond 0.05 x mean element size | The Abaqus default; CalculiX would accept them silently. |
| 5. Rounding stress of section 9 | 0.1 % of the largest stress on the cut | One twentieth of the 2 % tolerance. |
| 6. Two meshes of the submodel | the program's normal convergence check | The submodel exists to resolve a peak. |

Check 1 is necessary, not sufficient (Abaqus 1.1.23). That is why check 2 is there. Stresses within one parent element of the cut are not reported as a maximum: the mapped displacement has a kink at every edge of the parent mesh (my reading).

## 12. Benchmarks for submodelling, with numbers

### S1. Kirsch plate with exact displacements on the cut
Stresses: https://www.fracturemechanics.org/hole.html . Displacements for tension sigma along x, plane stress, kappa = (3 - nu)/(1 + nu), q = a^2/r (my calc, checked against Hooke's law to 1E-12):
- u_r = sigma/(8G) [ (kappa - 1) r + 2 q + cos 2t (2 r + 2 (kappa + 1) q - 2 a^4/r^3) ]
- u_t = -sigma/(8G) sin 2t [ 2 r + 2 (kappa - 1) q + 2 a^4/r^3 ]

Definition: quarter of a square of half width 4 a, a = 5 mm, sigma = 100 MPa, E = 210,000 MPa. In a 3-D model use nu = 0, then every plate thickness is exactly in plane stress. Target: 300 MPa at the hole, at 90 degrees to the load. This tests the submodel without any parent.

### S2. Plate with a hole, coarse parent and submodel
- KTU paper (section 10): square plate 300 x 300 mm, hole 30 mm, 100 MPa. Its coarse parents give 273, 289 and 298 MPa, the submodels driven by displacements 306, 309 and 311, those driven by forces 346.5, 330 and 321, its finest full model 308.4. The formula value it uses is 303.5 MPa.
- Exact value for the square plate: **308.61 MPa** (my calc, series solution; my finite-element routine gives 308.60, Appendix B). The formula (Peterson's fit to Howland) is for a long strip, 1.7 % lower. So the displacement submodels are within -0.9 % and +0.8 % of the exact value, the force submodels 4 to 12 % too high.
- The program's own plate (tests/bench_adapt.py, half width 20, half length 50, radius 5, 100 MPa): **324.8 MPa** (my calc, factor 3.24824 on the gross stress, 3.2484 by finite elements); the fit gives 324.3.

### S3. Ansys VM142
Source: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM142.html . Square plate 12 x 12 x 1 in, hole 1 in, E = 30E6 psi, nu = 0.3, 1,000 psi. Vendor's target 3,018 psi, coarse model 2,721, submodel 2,975. The exact value for the square plate is **3,059.5 psi** (my calc): the vendor's target is a strip value 1.4 % low, its submodel is 2.8 % low. Compare with the exact value.

### S4. Shoulder fillets
- **Stepped round bar in tension: used.** Oda, Takahata, Yamashita, Noda, 2026, free on J-STAGE: https://www.jstage.jst.go.jp/article/jjsde/61/3/61_2025.3043/_article/-char/en . "Peterson's stress concentration factor is found to have an error of up to 25% in tension and up to 15% in bending." With the paper's formulas (Appendix B) for D/d = 1.5, r/d = 0.1: **Kt = 2.110** on the small section; Peterson's fit gives 1.860 (my calc). The paper states about 1 % for the related notched bars and nothing for stepped bars, so I checked it: my finite-element routine gives 2.117 (+0.3 %). A program that agrees with the textbook curve here is 12 % low.
- **Stepped round bar in bending: extra, no limit.** Table 3 of the paper prints 1.834 for D/d = 1.5 and 1.855 for D/d = 2, both at r/d = 0.1. My routine gives 1.801 and 1.826, 1.6 to 1.8 % less. This case needs a half model in 3-D.
- **Stepped flat bar in tension, measured: not usable as a limit.** Frocht, NACA TN 2442, table IV, https://ntrs.nasa.gov/api/citations/19930083271/downloads/19930083271.pdf . Model B, D/d = 1.50: k = 2.54 at r/d = 0.0586, 2.43 at 0.0683, 2.30 at 0.0780, with a stated error of "about 2 percent" for r/d of 0.05 and more. A converged plane-stress calculation gives 2.74, 2.60 and 2.49 (my calc), 7 to 8 % more. The same routine returns the exact factors of plates with a hole within 0.05 %. So the difference lies in the measurement, and textbook curves that rest on such tests can be off in the same way (my reading). A correct program would fail against these numbers.

### S5. Code_Aster ZZZZ230 (and SSLS130)
Source: https://codeaster.gitlab.io/doc/docaster/manuals/man_v/v1/v1.01.230/index.html . Unit square, plane strain, E = 1.0E5 N/m2, nu = 0.3, bottom edge held, FX = 1.E4 and FY = 2.E4 N on the top edge; submodel = the quarter from (0, 0) to (0.5, 0.5). Target at (0.25, 0.25): DX = 1.116E-1 m, DY = 8.777E-2 m, the same in parent and submodel.
The target belongs to the coarse parent (16 elements with 8 nodes): "La tolérance du TEST_RESU est dans ce cas assez élevé du fait du maillage réalisé grossièrement sur le premier modèle." Finer meshes go to 0.1137 and 0.0873 (my calc), +1.9 % and -0.5 %. The better test is therefore the submodel against its own parent: in my calculation they differ by up to 0.7 % at that point for a parent of 4 x 4 elements and by less than 0.05 % from 8 x 8 on.
SSLS130 (https://codeaster.gitlab.io/doc/docaster/manuals/man_v/v3/v3.03.130/index.html , plate with a hole in shells, tolerance 2 %) prints stresses but no plate dimensions (only a figure): **NOT CONFIRMED**, not used.

### S6. A submodel that must fail, with a known wrong answer
Definition: S1, but the cut carries the displacements of the plate **without** a hole, and the outline is a circle of radius R; nu = 0. Exact wrong peaks (my calc): **1.9076** sigma at R/a = 2, **2.5568** at 4, **2.9137** at 10. The von Mises jump on the cut is 66 %, 25 % and 4.8 % of sigma.
The program must reproduce these peaks and must refuse the green mark in all three cases.

### S7. Added rigid motion
S1 with a translation of 10 mm in every direction and a linearised rotation of 0.001 rad added to the displacements on the cut. The stress must not change. Done once in memory and once through the .dat file, this shows the rounding of section 9.

### S8. Patch test
A parent with a uniform stress state and a submodel with a different mesh inside it: the submodel must return the uniform stress.

### S9. NAFEMS LE1 as a chain
Target: "Tangential edge stress" at D "is 92.7 MPa" (https://ceae-server.colorado.edu/v2016/books/bmk/ch04s02anf01.html ). Parent: the elliptic membrane with a coarse mesh; submodel: the region around D with a fine mesh. The program's full models give 92.64 to 92.74 MPa today (README).

---

# Part C. For this program

## 13. Recommended approach

**Connectors**
1. One object for all: two patches, two reference points, six stiffnesses, optional preload (section 2). Bolt, pin, spring, bearing and shell spot weld are presets of it. The distributed tie is the default. The rigid tie is offered with a note about hot spots.
2. Preload in two stages, always: stage 1 all connectors force-controlled together with the loads that exist before tightening; stage 2 lengths locked, then the working load (section 3).
3. A preloaded bolt needs contact, or a bond, between the clamped parts.
4. Solvers: CalculiX (`*EQUATION` + SPRINGA) and scikit-fem (own matrix) for connectors without contact; CalculiX (quadratic mesh, penalty contact) and Kratos (its own linear mesh, mortar contact, prestressed truss) for joints with contact. They are independent in elements, assembly, contact method and preload route. The coupling coefficients come from two code paths (nodal weights and facet integrals) and are checked by equilibrium. Code_Aster replaces Kratos here once plan item S1 is done, because it brings its own coupling. Until then nothing new has to be installed.
5. The solid bolt with `*PRE-TENSION SECTION` is built as well, for the benchmarks: it is the only model in reach that has no spider.
6. Results per connector: axial force with and without the preload, shear force, bending moment at both ends, torque; clamp force left; reserve against separation and slip; factor of safety by the formula of section 1.3; for torque input the range of the preload.
7. Checks in every run: each preload reached after stage 1 within 0.1 %; shortening unchanged in stage 2; forces and moments on the two patches balance; loads, supports and connectors balance within 0.1 %.

**Submodelling**
1. The user picks a region. The program cuts the CAD there (also through bodies), meshes it finer and repeats the loads and fixtures that lie inside.
2. Displacement cut only, linear static only, no contact and no connector across the cut.
3. Two complete chains: CalculiX parent, own P2 mapping from the .dat file, CalculiX submodel; scikit-fem parent, `probes`, scikit-fem submodel. The mapping routines are different code. CalculiX's own `*SUBMODEL` is a third check in the benchmarks.
4. The checks of section 11 decide about the green mark. The window shows the stress along the cut in both models.

**Agreement between the two solvers in a study** (fixed now)

| Output | Limit | Reason |
|---|---|---|
| Axial, shear and torque values, no contact | 2 % | the program's static tolerance |
| The same with contact | 3 % | the program's contact tolerance |
| Bending moment | same limits, but differences below N d/800 count as zero | that moment makes a bending stress of 1 % of the axial stress in the shank (my calc) |
| Shear force | same limits, but differences below 1 % of the axial force count as zero | friction in contact leaves small shear forces of either sign |
| Change of the bolt force by the working load | 10 % of the change, or 1 % of the preload if that is larger | the change is a small difference of two large numbers: in C5 it is 1/19 of the bolt force |
| Peak stress of a submodel | 2 % | the program's static tolerance |

## 14. Benchmarks with pass limits, fixed before any run

| # | Case | Reference | Limit | Why this limit |
|---|---|---|---|---|
| C1 | Springs in series | 0.100 and 0.050 mm, 100 N, 666.667 N/mm | 0.1 % | exact statics; only output digits and solver residuals enter |
| C2 | Pin with torsion spring (SOLIDWORKS) | 0.005 in | 1 % | vendor's own result is +0.05 %; the arm's elasticity is the only other term |
| C3 | Half solid, half beam (SSLX200) | 8.3333E-5, 1.6667E-4, -2.5E-4 m; -0.3333 and 1.6667 N/m2 | 0.5 % displacement, 1 % stress | exact for both halves; nodal stress averaging needs the 1 % |
| C4 | Pre-tension section (VM225, MECH-028) | 250 psi; 19.635 N for 1E-7 m | 0.5 % | uniform stress, no mesh error; Ansys ratio 1.0 |
| C5 | One-dimensional joint | 21,137.66 and 22,275.31 N; separation 22,567.39 N; gap 0.0180257 mm | force 0.5 %; increase over the preload 2 %; separation 1 %; gap 2 % | exact. The increase is judged alone because 0.5 % of the force would hide a 9 % error in the load share. Contact stiffness and load steps need the 1 to 2 % |
| C5b | The same without the lock | 20,000 N at 10,000 N | must fail C5 | proves that the test sees the lock |
| C6 | Strathclyde bolt | load share 0.029 (simple FE); all published values 0.013 to 0.039 | solid bolt 0.029 +/- 0.005; connector inside 0.013 to 0.039 | the chart can be read to +/-0.002 in the share; the two measured series give 0.035 to 0.039 and 0.020 to 0.026, so a tighter band for the connector would have no basis |
| C7 | M64 joint, load at head and nut | bolt force 1,892 kN at 1,200 kN; load share 0.166; separation 2,060 kN | 2 %; +/-10 %; 3 % | the three published answers (hand, FE with and without threads) lie inside these bands |
| C8 | Blind flange M16 (CERN) | 70.8 kN clamp force | none | dimensions incomplete; information only |
| C9 | Formula sheet (Shigley 8-5, ECSS M6) | values of section 7, C9 | 0.5 % | arithmetic; printed with 3 to 5 digits. The 1.829E7 value is left out until it is explained |
| C10 | Bolt pattern | 278.125 / 371.875 / 128.125 / 221.875 and 38.503 / 87.063 / 67.315 / 103.096 lbf | 1 % | bending of real bolts changes the answer by up to 0.33 % |
| C11 | Shaft on two bearings | 0.1132739 mm, 500 N; with tilt stiffness 0.0846674 mm, 9,436.3 N mm | deflection and moment 2 %, forces 0.5 % | beam formula against a 3-D shaft; forces are statics |
| C12 | Pin in double shear | 5,000 N; 75,000 N mm; 0.0134903 mm | 0.5 %; 1 %; 2 % | statics; the program's static tolerance. Half of the deflection is shear: kappa 0.89 instead of 0.886 changes it by 0.2 %, a forgotten kappa by 5.6 % (my calc), which must fail |
| C13 | Spot weld in a round sheet | 362,268 and 1,374.1 N/mm; 178,743 N mm/rad | 3 % | plate theory; the shear correction alone is 0.8 to 2.2 %, the 3-D rim of the nugget is not in it |
| C13b | Lap coupon, one weld | shear = F, moment at mid-height 0 | force 0.5 %; moment below 1 % of F (t1+t2)/2 | statics and symmetry |
| S1 | Kirsch, exact cut | 300 MPa | 1 % | no parent error; only the mesh at the hole |
| S2 | Plate with hole, coarse parent | 308.61 MPa (KTU), 324.8 MPa (own plate) | 2 % | program's static tolerance; the paper's own submodels are within 0.9 % |
| S3 | VM142 | 3,059.5 psi | 2 % | as S2; the vendor's own 2,975 psi would fail (-2.8 %) |
| S4 | Round bar with fillet, tension | Kt 2.110 | 3 % | 1 % for the paper's formula + 2 % for the program; my own calculation gives 2.117 |
| S4b | Round bar in bending; flat bar of NACA TN 2442 | 1.834; 2.54, 2.43, 2.30 | none | information only: a correct calculation is 1.8 % below the first and 7 to 8 % above the others |
| S5 | ZZZZ230 | 1.116E-1, 8.777E-2 m; submodel against its own parent | 3 %; 0.2 % | tolerance of the source, whose parent is coarse; with a parent of 8 x 8 quadratic elements or finer only the mapping is left, my calculation gives 0.04 % |
| S6 | Hole missing in the parent | 1.9076, 2.5568, 2.9137 sigma | 2 %, and all three flagged | the wrong answer is known exactly; the flag is the real test |
| S7 | Added rigid motion | no change of stress | 0.1 % in memory | linear theory: none at all |
| S8 | Patch test | uniform stress | 1E-6 in memory, 1E-4 through the .dat file | in memory only the residual of the equation solver; through the file rounding of 1E-6 x region size / element size (my calc), for up to 100 parent elements across |
| S9 | NAFEMS LE1 chain | 92.7 MPa | 2 % | the program's limit for the full model |

A limit is never widened after a run. If a case fails, the cause is looked for in the model, or the feature stays switched off for that case.

## 15. What the user must give

| Connector | Required | Default, shown in the window |
|---|---|---|
| Bolt with nut | hole edge (or face) at the head and at the nut; shank diameter; preload as force, or torque and K | head and nut diameter 1.5 d; steel; K = 0.20; distributed tie; substitution lengths of section 5.3 on |
| Screw in a threaded part | hole edge at the head; cylindrical face of the thread; engaged length; shank diameter; preload | as above, thread 0.33 d; torque formula with the factor 1.2 as in SOLIDWORKS |
| Washer | outer diameter, thickness, material | none. It adds to the grip length and widens the patch by 2 t tan 30 degrees, at most to its own diameter (my reading; the 30 degrees are Shigley's cone) |
| Strength check | thread pitch or stress area, strength value, required factor | no default: without it no factor is shown |
| Slip check | friction coefficient between the parts | none: without it "slip not checked" |
| Pin | two or more coaxial cylindrical faces; diameter; ring yes/no; key yes/no | steel; distributed tie |
| Spring | two parallel faces, two concentric cylinders or two points; stiffness normal, tangential, rotational; total or per area; tension only / compression only | tangential and rotational 0; preload 0 |
| Bearing | cylindrical face of the shaft and of the housing; radial, axial and tilt stiffness | self-aligning (tilt 0); torsion free, with a small stabilising stiffness that is reported |
| Spot weld | two touching sheet faces, points, nugget diameter | warning outside 0.5 (t1+t2) < D < (t1+t2) and above a thickness ratio of 3 |
| Submodel | a solved, VERIFIED parent; the region; mesh size at the detail | cut at 4 detail sizes from the centre of the detail, second cut at 6. Detail size = hole radius; for a fillet the larger of its radius and the step height (my reading) |

## 16. Cases to refuse, with the reason in the window

| Case | Reason to show |
|---|---|
| Preloaded bolt through parts with neither contact nor bond between them | the preload would pull the parts into each other |
| Patch with nodes on one line, or with too few nodes to define a rotation | the tie cannot carry a moment (section 2.1) |
| Bolt ends in compression in stage 2 | a bolt carries tension only; the connector is loose. Solve again without it, or model the bolt |
| Shear in a joint larger than friction x clamp force | the joint slips; both ends of a connector are fixed to the parts, so the slip cannot be shown (section 2.3) |
| Axis of a preloaded connector turns by more than 0.01 rad (0.57 degrees) | the constraint keeps its direction; the preload then has a false side force of 1 % (my calc: sin 0.01). Forum: the "MPCs are linear so they don't rotate with the large rotation of the bolt" |
| Connectors in frequency, buckling, dynamic or fatigue studies | open solver bugs 226 and 233; not benchmarked |
| Preload above the bolt's strength x stress area | the bolt would yield while it is tightened; the shank is elastic in this model |
| Cylindrical faces that are not coaxial, more than 10 faces on a pin | the pin has one axis |
| Weld strength or weld fatigue from a spot weld connector | it gives forces, not strength (section 6) |
| Bolted joint where both solvers use the same coarse linear mesh | both are too stiff in the same way (section 4.8) |
| Submodel cut through a contact pair, a connector or a pre-tension section | the forces across the cut would not be known. Abaqus: "any pre-tension section should not cross regions where driven nodes are specified" |
| Submodel of an unverified, nonlinear, plastic or time-dependent parent | the cut would need the whole load history |
| Detail that is missing in the parent, unless the cut is at 12 or more detail sizes (section 15) | error above 2 % even in the ideal case (section 10) |
| Submodel that fails check 1, 2 or 3 of section 11 | show which check failed and by how much; result without the green mark |
| Cut nodes outside the parent mesh, or rounding stress above 0.1 % | sections 9 and 11 |
| Different temperatures in parent and submodel | the thermal strain would not match on the cut |

## 17. Open questions, in the order in which to try them

1. Does Kratos' mortar contact converge together with `LinearMasterSlaveConstraint` in one model? The builder for it exists (section 4.4), nobody here has run it. If it does not, Kratos cannot be the second solver for preloaded joints. The alternatives are a frictionless contact in our own scikit-fem code, or Code_Aster.
2. Does `*BOUNDARY, FIXED` hold a pre-tension section when the bolt is held nowhere else (forum topic 2548 disagrees with itself)? C5 answers it.
3. Which of the bugs of section 4.2 are fixed in the bundled CalculiX 2.24? The example decks are in the issues.
4. How many patch nodes can one connector have before the dense block costs too much time in CalculiX?
5. How close is the connector to the solid bolt when the load enters away from the bolt (C6)? The published answers differ by a factor of three among themselves.
6. Is 3 % on the cut (section 11) reachable next to free edges, where nodal stresses are noisy? The limit comes from a smooth plane problem. If it is not reachable, the check has to compare somewhere else on the cut, not with a wider limit.
7. Not found: a free measured stiffness of a spot-welded lap coupon; the full dimensions of the CERN flange, of the M64 parts and of SSLS130; the nodes tied in Code_Aster's RBE3 test SSLV157 (https://codeaster.gitlab.io/doc/docaster/manuals/man_v/v3/v3.04.157/index.html ), whose Nastran values would otherwise be a good direct test of the averaging relation.

---

## Appendix A. Sources that could not be read, and were not used

| Source | Why |
|---|---|
| VDI 2230 Parts 1 and 2 | licensed standard, not sought; slides of Part 2 on a PTC community page: 404 |
| Howland 1930, https://royalsocietypublishing.org/doi/pdf/10.1098/rsta.1930.0002 | 403 |
| Kardak (chair Sinclair), "On an Effective Submodeling Procedure for Stresses Determined with Finite Element Analysis", https://repository.lsu.edu/gradschool_dissertations/306 | PDF 403; the abstract is readable: "When these last boundary-condition errors are controlled, and the discretization errors incurred by the FEA of ensuing submodels are also controlled, submodeling is effective." |
| Kim, Yoon, Kang 2007 (FE of bolted joints), Vivio 2009, on ScienceDirect | 403, paywalled |
| Noda and Takase 2003 / 2004; Tipton, Sorem, Rolovic; Lin, Wang, Pan; Palmonella et al.; Cormier et al. 1999; Sracic and Elke | paywalled, abstracts only |
| https://core.ac.uk/download/237394772.pdf , https://eprints.soton.ac.uk/366439 , Bristol research portal | 403 / 401 / 403 |
| https://danotes.mech.uwa.edu.au/threads/assemblies/assemblies.html ; a Cambridge and a Gdansk page | HTTP 525; hosts not found |
| Abaqus documentation at abaqus-docs.mit.edu | 410; the copy at ceae-server.colorado.edu was read instead |
| ANSYS conference papers of 2002 on submodelling | only unofficial uploads found, not opened |

Found but not opened: PNNL-32400, OSTI 1836908, several theses on bolted joints. The FAA report was read from the publisher's own PDF; its server refuses a plain curl download (403).

## Appendix B. Formulas behind the values marked "my calc"

- **Joint of section 3.2**: A_b = pi 10^2/4 = 78.540, A_m = pi (30^2 - 11^2)/4 = 611.825 mm2; k = E A/L; locked bolt: F_b = F_i + C P up to P = F_i/(1 - C), then F_b = P and gap = (P - F_i/(1 - C))/k_b. Initial stress equal to the preload: F_i (1 - C) = 17,724.7 N.
- **Shaft on bearings**: F L^3/(48 E I) + F L/(4 kappa G A) + F/(2 K_R), kappa = 0.8864 (section 2.2); with tilt stiffness K_t: theta = (F L^2/(16 E I))/(1 + K_t L/(2 E I)), M = K_t theta, minus M L^2/(8 E I).
- **Spot weld**: kappa = (3 - nu)/(1 + nu), D = E t^3/(12 (1 - nu^2)). In the plane: u = F/(2 pi (1 + kappa) G t) [kappa ln(b/a) - (b^2 - a^2)/(kappa (a^2 + b^2))]. Across: w = F/(16 pi D) [(b^2 - a^2) - 4 a^2 b^2/(b^2 - a^2) ln^2(b/a)] + F ln(b/a)/(2 pi (5/6) G t). Tilt of a thin plate: M/angle = 4 pi D/[ln(b/a) - (b^2 - a^2)/(b^2 + a^2)]; with shear from a one-dimensional numerical solution of the Mindlin plate (factor 0.9781 for t = 1, 0.99994 for t = 0.05). All three were checked by displacement of the rigid disc, force balance and energy.
- **Exact plate with a hole**: complex potentials with the traction on the hole exactly zero, outer edges fitted by least squares; remaining traction on the edges at most 2.3E-6 of the applied stress. Factors on the gross stress:

| d/W | square plate | the same by my finite elements | long strip (length 3 W or more) | Peterson's fit (eq. 1 of the KTU paper) |
|---|---|---|---|---|
| 1/12 | 3.0595 | 3.0595 | | |
| 0.1 | 3.0861 | 3.0860 | 3.0361 | 3.035 |
| 0.2 | 3.3601 | 3.3600 | 3.1526 | 3.149 |
| 0.3 | 3.8797 | 3.8793 | 3.3744 | 3.368 |
| 0.25, length 2.5 W | 3.2482 | 3.2484 | | 3.243 |

- **Small finite-element routine** (plain numpy, 9-node quadrilaterals, up to 17,000 nodes, a few seconds): plane stress, plane strain, axisymmetric, and the first harmonic for the bending of a round bar. Its own checks: the table above; the Kirsch plate with the exact displacements at 4 a, 3.0000; pure bending of a plain round bar, 1.0000; Saint-Venant's flexure of a round bar, normal stress to 1E-8, shear stress within 0.6 % and converging. Used for: section 10 (same values within 0.1 percentage points, ratio of error to jump 0.55 to 0.83), S6 (1.9078, 2.5568, 2.9137), S4 and S5.
- **Missing hole (section 10, S6)**: exact plane solution for the ring a < r < R with the parent's displacements or tractions at R; the parent field is uniform tension, or the Kirsch field of the smaller hole.
- **Stepped round bar** (paper in S4; a = d/2, t = (D - d)/2, rho = fillet radius): shallow factor K_s = (1 + sqrt(t/rho)) f(t/rho), deep factor K_d from Neuber's hyperbolic notch with a correction, K = (K_s - 1)(K_d - 1)/[(K_s - 1)^m + (K_d - 1)^m]^(1/m) + 1 with m = 1.8 in tension, times a polynomial in 2t/D. My program for the bending version reproduces table 3 of the paper to its last printed digit for D/d of 1.05 and more. For that, Neuber's formula had to be used in place of the paper's equation (11), which is misprinted.
- **Rounding**: `%12.5E` leaves an error of at most 5E-5 mm for values from 10 to 100 mm, 7 digits leave 5E-6 mm; false stress up to 2 E delta/h.
