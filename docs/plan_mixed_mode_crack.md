# Plan: crack growth that changes direction (mixed mode) - started 2026-12-09

Owner's instruction (2026-12-09): "once you finish implementing everything, start on the crack growth feature, run for
days it is fine". Today's crack model (`structural/fracture.py`) is a symmetry-plane HALF model: the crack lies in a
symmetry plane, so only mode I exists and the crack can only grow straight ahead (or along a curved front in that
plane). A crack that turns needs a different model.

## 1. Full-model crack (zero thickness, both faces)
* The crack is a surface embedded in the solid: built as a polygon (planar segments) that reaches past the part,
  `occ.fragment([(3, v)], [(2, s)])`, pieces outside the solid deleted, then meshed conformally (quadratic tets).
* Gmsh's `Crack` plugin duplicates the nodes of the crack surface (`PhysicalGroup` = crack faces,
  `OpenBoundaryPhysicalGroup` = the crack's edges on the outer surface: mouth + its edges on the top/bottom faces), so
  the two faces are free and separate; the FRONT nodes stay shared (the crack is closed at its tip).
  Experiment 2026-12-09 (scratchpad crackexp/embed.py): 10-node tets, 142 positions duplicated, none on the front. OK.
* Mesher output: both sides become boundary triangles with their own face tags (crack face A / B), no fixture.
* Refinement: a Ball / Distance field around the front line (the mesher already has Ball fields).

## 2. Mixed-mode stress intensity factors
* Interaction integral (domain form) at stations along the front (Moran & Shih 1987; Nakamura & Parks; Walters,
  Paulino & Dodds 2005 for 3-D curved fronts): I = integral of (sigma_ij u^aux_i,1 + sigma^aux_ij u_i,1
  - sigma_ik eps^aux_ik delta_1j) q_,j dV in local front coordinates (x1 along the advance, x2 normal to the crack
  plane, x3 along the front); K_I, K_II, K_III from I with the Williams plane-strain / anti-plane auxiliary fields:
  K_m = E' / 2 * I^(m) (m = I, II), K_III = mu * I^(III).
* Second, independent estimate: displacement correlation behind the front - opening (K_I), sliding (K_II), tearing
  (K_III) of the two crack faces, K = E'/4 sqrt(2 pi / r) * jump, extrapolated to r = 0.
* Same ring/q-function machinery as the J-integral (fracture.j_integral), on the solver's own displacement field:
  CalculiX and scikit-fem (two independent FE solutions) - the cross-check, as for J today.

## 3. Growth direction and rate
* Kink angle: maximum tangential stress (Erdogan & Sih 1963): theta = 2 atan[(K_I - sqrt(K_I^2 + 8 K_II^2)) / (4 K_II)]
  (0 for K_II = 0; -70.53 deg for pure mode II).
* Equivalent K for Paris' law: K_eq = cos(theta/2) [K_I cos^2(theta/2) - 3/2 K_II sin(theta)] (MTS).
* Each step: the front advances by da in the kinked direction (through-thickness fronts first: one kink angle per
  front, from the mid-thickness stations); the crack polygon gets a new segment; remesh; repeat. Cycles from
  Paris with K_eq.

## 4. Benchmarks (each on CalculiX and scikit-fem)
* M1 inclined centre crack, large plate, uniaxial tension: K_I = s sqrt(pi a) cos^2(beta), K_II = s sqrt(pi a)
  sin(beta) cos(beta) (beta from the load-normal), beta = 0, 30, 45, 60 deg; finite-width correction checked by a
  plate much wider than the crack (or Isida's tables). Tolerance ~3 %.
* M2 kink angle: from the computed K: beta = 45 -> theta = -53.13 deg (MTS), pure shear crack -> -70.53 deg.
* M3 crack path: an inclined edge/centre crack under mode I loading turns to run normal to the load within a few
  steps; the path angle converges to 90 deg to the load (and the two solvers' paths agree).
* M4 (optional) crack drawn towards a hole (Bittencourt et al. 1996 drilled-plate specimens) - experimental paths.

## 5. App
* Static study > Crack: a second kind "Full model (crack may turn)": crack defined by its mouth point on a face, its
  direction in the part and its length, through the thickness (plate normal); growth steps as today.
* Results: K_I, K_II, K_III along the front, kink angle, path drawn, cycles; banner verified when both solvers agree.
* Limits to state: linear elastic, small strain, through-thickness fronts kink as a whole (no twisting), no contact
  of the crack faces (closing faces may interpenetrate under compression - checked and warned).

## Status (2026-12-09 evening)
- [x] Gmsh Crack plugin works with quadratic tets (experiment)
- [x] mesher: geometry["crack_surface"] (polygons, embedded pieces kept, outside pieces deleted, curves sorted into
      open / kink / front - curves EMBEDDED in an outer face count as open), plugin after meshing, faces CRACK_A_TAG /
      CRACK_B_TAG, mesh.crack_front; outer faces mapped back to the original tags (_match_faces)
- [x] mixed.py: interaction integral (K_I, K_II, K_III), displacement correlation, MTS kink angle, K_eq
- [x] tests/check_mixed_exact.py (exact Williams field on the cracked mesh): ALL PASS - K within 0.02 % (outer ring)
      / 0.57 % (inner); trap found: the mid-side nodes of the crack faces must get theta = +-pi by side too
- [x] tests/bench_crack_mixed.py M1/M2: ALL PASS on CalculiX, scikit-fem, Elmer (Kratos agreed at 0 deg; 6 GB):
      K_I / K_II within 1 % of Tada at 0-60 deg, crack-face jump within 2 %, kink -53.24 vs -53.13 deg. Plate must
      be tall (H = 2 W): a restrained bottom edge 100 mm away added sigma_xx and +4 % on K_I at 30 deg.
      Elmer fixes: iterative solver above 60k unknowns (32-bit UMFPack ran out), result order by identity
      (nearest-point mapping swapped the crack faces: K_I +26 %)
- [x] crack_path.py: initial paths, polygons, refinement, fronts from the mesh, evaluate, advance (MTS + Paris
      weights), grow, setup
- [x] tests/bench_crack_path.py (M3 path): ALL PASS (kink -53.2, then |K_II|/K_I <= 0.014, 6.6 deg from normal,
      solvers within 0.005 mm). First run: CalculiX failed on a surface triangle at the centre
      junction (plugin left it on the old node) -> mesher._reattach_to_tets; then 14 element faces open INSIDE the
      part: the two half-cracks faced opposite ways -> crack_path._chains (one chain tip to tip); the mesher now
      checks every crack mesh: free element faces == boundary triangles, else an error
- [x] GUI: Crack panel model switch + full-model inputs + checks; run thread (mesh with the crack, growth per solver),
      results text, verdict rows (K_I / |K_II| per tip; K_II judged on K_I's scale), report text, tree label
- [x] tests/gui_smoke_crack_full.py: ALL PASS (K within 1.3 %, growth VERIFIED, cycles 71,632 / 71,715)
- [x] Elmer allowed for the full model (after the two Elmer fixes)
- [x] run_all entries (87 cases), README section
- [x] exe rebuilt (build 202612092254): bundle self-test ALL PASS, package contains the crack feature

## Not covered (limits, stated in the README)
fronts that twist or curve inside the part, crack-face contact (a closing tip stops the run), variable-amplitude
loading, drawing the grown path in the 3D view (listed in the Results table instead)
